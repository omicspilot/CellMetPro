"""Pathway-level aggregation and analysis.

This module aggregates reaction-level scores into pathway scores
and provides pathway enrichment analysis using Gene Ontology (GO) terms.
"""

from __future__ import annotations

import logging
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Literal

import numpy as np
import pandas as pd
from scipy import stats

from cellmetpro.analysis._multitest import adjust_pvalues
from cellmetpro.core.compass import REVERSE_SUFFIX

if TYPE_CHECKING:
    import cobra

logger = logging.getLogger(__name__)

GO_NAMESPACES = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}
# Relations along which annotations propagate (true-path rule)
PROPAGATING_RELATIONS = ("part_of",)
LOW_GO_MATCH_RATE = 0.5


def _collapse_directions(ids: set[str], universe: set[str]) -> set[str]:
    """Count a reaction once: map COMPASS ``<id>_neg`` rows onto ``<id>``.

    Both directions of a reversible reaction share genes and subsystem, so
    testing them as two units double-counts the reaction in over-representation
    tests. ``<id>_neg`` is folded only when ``<id>`` is also in ``universe``
    (otherwise it is the reaction's only scored direction).
    """
    n = len(REVERSE_SUFFIX)
    return {
        i[:-n] if i.endswith(REVERSE_SUFFIX) and i[:-n] in universe else i for i in ids
    }


def _significant_mask(
    results: pd.DataFrame,
    pval_col: str,
    threshold: float,
    direction: Literal["both", "up", "down"],
) -> pd.Series:
    """Significant rows, optionally restricted to one effect direction."""
    mask = results[pval_col] < threshold
    if direction == "both":
        return mask
    effect_col = "cohens_d" if "cohens_d" in results.columns else "log2fc"
    if effect_col not in results.columns:
        raise ValueError("direction filtering needs a 'cohens_d' or 'log2fc' column")
    if direction == "up":
        return mask & (results[effect_col] > 0)
    if direction == "down":
        return mask & (results[effect_col] < 0)
    raise ValueError(f"direction must be 'both', 'up' or 'down', got {direction!r}")


class PathwayAnalyzer:
    """Aggregate reactions into pathway-level scores.

    Parameters
    ----------
    reaction_scores : pd.DataFrame
        Reaction activity scores (reactions x cells).
    model : cobra.Model
        Metabolic model for pathway annotations.

    Attributes
    ----------
    pathway_scores : pd.DataFrame
        Pathway-level aggregated scores.
    pathway_mapping : dict
        Mapping of reactions to pathways.
    """

    def __init__(
        self,
        reaction_scores: pd.DataFrame,
        model: cobra.Model,
    ) -> None:
        self.reaction_scores = reaction_scores
        self.model = model
        self.pathway_scores: pd.DataFrame | None = None
        self.pathway_mapping: dict | None = None

    def get_pathway_mapping(self) -> dict[str, list[str]]:
        """Extract pathway-to-reaction mapping from model subsystems.

        Returns
        -------
        dict
            Mapping of pathway/subsystem names to reaction IDs.
        """
        pathway_mapping: dict[str, list[str]] = {}

        for reaction in self.model.reactions:
            subsystem = reaction.subsystem
            if subsystem:
                members = pathway_mapping.setdefault(subsystem, [])
                members.append(reaction.id)
                # COMPASS scores the reverse direction as "<id>_neg"
                if reaction.lower_bound < 0:
                    members.append(reaction.id + REVERSE_SUFFIX)

        self.pathway_mapping = pathway_mapping
        return pathway_mapping

    def aggregate(
        self,
        method: Literal["mean", "median", "sum", "max"] = "mean",
    ) -> pd.DataFrame:
        """Aggregate reaction scores to pathway level.

        Parameters
        ----------
        method : str
            Aggregation method: 'mean', 'median', 'sum', or 'max'.

        Returns
        -------
        pd.DataFrame
            Pathway scores (pathways x cells).
        """
        if self.pathway_mapping is None:
            self.get_pathway_mapping()

        agg_funcs: dict[str, Callable[..., np.ndarray]] = {
            # NaN = blocked direction / failed solve: ignore, don't propagate
            "mean": np.nanmean,
            "median": np.nanmedian,
            "sum": np.nansum,
            "max": np.nanmax,
        }
        agg_func = agg_funcs[method]

        results = {}
        assert self.pathway_mapping is not None
        for pathway, reactions in self.pathway_mapping.items():
            # Get reactions that exist in our scores
            available_reactions = [
                r for r in reactions if r in self.reaction_scores.index
            ]
            if available_reactions:
                pathway_data = self.reaction_scores.loc[available_reactions]
                results[pathway] = agg_func(pathway_data.values, axis=0)

        self.pathway_scores = pd.DataFrame(
            results, index=self.reaction_scores.columns
        ).T

        return self.pathway_scores

    def enrich(
        self,
        differential_results: pd.DataFrame,
        method: Literal["ora"] = "ora",
        direction: Literal["both", "up", "down"] = "both",
    ) -> pd.DataFrame:
        """Perform pathway enrichment analysis using subsystems.

        Parameters
        ----------
        differential_results : pd.DataFrame
            Results from differential analysis with 'reaction' column.
        method : str
            Enrichment method: 'ora' (Over-Representation Analysis).
        direction : {"both", "up", "down"}
            Only count significant reactions with a positive ("up", higher in
            group1) or negative ("down") effect; "both" pools them.

        Returns
        -------
        pd.DataFrame
            Enrichment results with pathway names and statistics.

        Notes
        -----
        Reactions, not genes, are the units, and the two COMPASS directions of a
        reaction are counted once. Fisher's test still assumes reactions are
        independent, which they are not (shared GPRs, coupled fluxes), so
        p-values are anti-conservative: use them to rank pathways, not as
        calibrated error rates.
        """
        if self.pathway_mapping is None:
            self.get_pathway_mapping()

        # Get significant reactions (use padj_bh < 0.05 if available)
        pval_col = "padj_bh" if "padj_bh" in differential_results.columns else "pvalue"
        sig_mask = _significant_mask(differential_results, pval_col, 0.05, direction)
        sig_reactions = set(differential_results[sig_mask]["reaction"])

        # Background = all tested reactions
        background = set(differential_results["reaction"])

        return self._ora_enrichment(sig_reactions, background)

    def _ora_enrichment(
        self,
        sig_reactions: set,
        background: set,
    ) -> pd.DataFrame:
        """Over-Representation Analysis using Fisher's exact test."""
        results = []
        universe = set(background)
        sig_reactions = _collapse_directions(set(sig_reactions), universe)
        background = _collapse_directions(universe, universe)

        assert self.pathway_mapping is not None
        for pathway, reactions in self.pathway_mapping.items():
            pathway_reactions = _collapse_directions(set(reactions), universe)
            pathway_reactions &= background

            if len(pathway_reactions) == 0:
                continue

            # Contingency table:
            #                    In Pathway  | Not in Pathway
            # Significant      |     a       |      b
            # Not Significant  |     c       |      d

            a = len(sig_reactions & pathway_reactions)
            b = len(sig_reactions - pathway_reactions)
            c = len(pathway_reactions - sig_reactions)
            d = len(background - sig_reactions - pathway_reactions)

            # Fisher's exact test
            _, pval = stats.fisher_exact([[a, b], [c, d]], alternative="greater")

            # Fold enrichment
            expected = len(sig_reactions) * len(pathway_reactions) / len(background)
            fold_enrichment = a / expected if expected > 0 else 0

            results.append(
                {
                    "pathway": pathway,
                    "n_sig_in_pathway": a,
                    "n_pathway_total": len(pathway_reactions),
                    "n_sig_total": len(sig_reactions),
                    "n_background": len(background),
                    "fold_enrichment": fold_enrichment,
                    "pvalue": pval,
                }
            )

        results_df = pd.DataFrame(results)

        if len(results_df) > 0:
            padj = adjust_pvalues(results_df["pvalue"], method="fdr_bh")
            results_df["padj"] = padj
            results_df = results_df.sort_values("pvalue")

        return results_df


class GOEnrichmentAnalyzer:
    """Perform Gene Ontology (GO) enrichment analysis.

    This class maps reactions to GO terms via their associated genes
    and performs over-representation analysis.

    Parameters
    ----------
    model : cobra.Model
        Metabolic model with gene-reaction associations.
    go_annotations : pd.DataFrame
        GO annotations with columns: 'gene_id', 'go_term', 'go_name', 'namespace'
        and optionally 'db_object_id' (e.g. UniProt / MGI / Ensembl ID from
        a GAF file).
    go_dag : GODag, optional
        Ontology from :func:`load_go_obo`. When given, every annotation is
        propagated to all ancestor terms (``is_a`` and ``part_of``, the GO
        true-path rule), alternative IDs are resolved, and term names /
        namespaces are filled in. Without it only direct annotations count,
        so general terms are under-annotated.
    gene_id_source : str
        Model gene field matched against the annotations' ``gene_id`` /
        ``db_object_id``: ``"id"``, ``"name"``, an annotation key (e.g.
        ``"hgnc.symbol"``), or ``"auto"`` (default: whichever matches most
        model genes). Matching is case-insensitive.

    Example
    -------
    >>> # Load GO annotations (from GAF file or custom mapping)
    >>> go_df = pd.DataFrame({
    ...     'gene_id': ['gene1', 'gene1', 'gene2'],
    ...     'go_term': ['GO:0006096', 'GO:0005737', 'GO:0006096'],
    ...     'go_name': ['glycolysis', 'cytoplasm', 'glycolysis'],
    ...     'namespace': ['BP', 'CC', 'BP']
    ... })
    >>> analyzer = GOEnrichmentAnalyzer(model, go_df)
    >>> enrichment = analyzer.enrich_reactions(significant_reactions)
    """

    def __init__(
        self,
        model: cobra.Model,
        go_annotations: pd.DataFrame,
        go_dag: GODag | None = None,
        gene_id_source: str = "auto",
    ) -> None:
        self.model = model
        self.go_annotations = go_annotations
        self.go_dag = go_dag
        self.gene_id_source = gene_id_source

        self.term_names, self.term_namespaces = self._build_term_metadata()

        # Model gene ID -> GO terms (annotation keys translated to model genes)
        self.gene_to_go = self._build_gene_to_go_mapping()

        # Build reaction-to-gene mapping from model
        self.reaction_to_genes = self._build_reaction_to_genes_mapping()

    def _build_term_metadata(self) -> tuple[dict[str, str], dict[str, str]]:
        names: dict[str, str] = {}
        namespaces: dict[str, str] = {}
        for row in self.go_annotations.itertuples(index=False):
            term = str(row.go_term)
            if getattr(row, "go_name", ""):
                names.setdefault(term, str(row.go_name))
            if getattr(row, "namespace", ""):
                namespaces.setdefault(term, str(row.namespace))
        if self.go_dag is not None:
            names.update(self.go_dag.names)
            namespaces.update(self.go_dag.namespaces)
        return names, namespaces

    def _annotation_key_to_go(self) -> dict[str, set[str]]:
        """Upper-cased annotation identifier -> GO terms (propagated if DAG)."""
        key_to_go: dict[str, set[str]] = {}
        id_cols = [
            c for c in ("gene_id", "db_object_id") if c in self.go_annotations.columns
        ]
        for row in self.go_annotations[[*id_cols, "go_term"]].itertuples(index=False):
            term = str(row[-1])
            if self.go_dag is not None:
                term = self.go_dag.alt_ids.get(term, term)
            for key in row[:-1]:
                if isinstance(key, str) and key:
                    key_to_go.setdefault(key.upper(), set()).add(term)
        if self.go_dag is not None:
            dag = self.go_dag
            for key, terms in key_to_go.items():
                key_to_go[key] = terms | set().union(*(dag.ancestors(t) for t in terms))
        return key_to_go

    def _build_gene_to_go_mapping(self) -> dict[str, set[str]]:
        """Map model gene IDs to GO terms via the chosen identifier source."""
        key_to_go = self._annotation_key_to_go()
        genes = list(self.model.genes)

        def identifiers(gene: cobra.Gene, source: str) -> list[str]:
            if source == "id":
                values: object = gene.id
            elif source == "name":
                values = gene.name
            else:
                values = gene.annotation.get(source, [])
            if isinstance(values, str):
                values = [values]
            return [str(v).upper() for v in values if v]  # type: ignore[attr-defined]

        def mapping_for(source: str) -> dict[str, set[str]]:
            out: dict[str, set[str]] = {}
            for gene in genes:
                terms: set[str] = set()
                for identifier in identifiers(gene, source):
                    terms |= key_to_go.get(identifier, set())
                if terms:
                    out[gene.id] = terms
            return out

        if self.gene_id_source != "auto":
            mapping = mapping_for(self.gene_id_source)
        else:
            sources = ["id", "name"] + sorted(
                {k for g in genes for k in g.annotation if k != "sbo"}
            )
            candidates = {src: mapping_for(src) for src in sources}
            self.gene_id_source = max(candidates, key=lambda c: len(candidates[c]))
            mapping = candidates[self.gene_id_source]

        if genes and key_to_go:
            rate = len(mapping) / len(genes)
            message = (
                f"GO annotations matched {len(mapping)}/{len(genes)} model genes "
                f"({rate:.1%}) via '{self.gene_id_source}'"
            )
            if rate < LOW_GO_MATCH_RATE:
                warnings.warn(
                    f"{message}. Unmatched genes make their reactions look "
                    f"unannotated; check species and identifier type, or set "
                    f"gene_id_source.",
                    UserWarning,
                    stacklevel=3,
                )
            else:
                logger.info(message)
        return mapping

    def _build_reaction_to_genes_mapping(self) -> dict[str, set[str]]:
        """Build mapping from reaction IDs to gene IDs."""
        reaction_to_genes: dict[str, set[str]] = {}

        for reaction in self.model.reactions:
            genes = {g.id for g in reaction.genes}
            if genes:
                reaction_to_genes[reaction.id] = genes

        return reaction_to_genes

    def get_reaction_go_terms(self, reaction_id: str) -> set[str]:
        """Get all GO terms associated with a reaction via its genes.

        Parameters
        ----------
        reaction_id : str
            Reaction ID.

        Returns
        -------
        set
            Set of GO term IDs.
        """
        go_terms: set[str] = set()

        genes = self.reaction_to_genes.get(reaction_id)
        if genes is None and reaction_id.endswith(REVERSE_SUFFIX):
            # COMPASS reverse direction "<id>_neg" shares the reaction's genes
            genes = self.reaction_to_genes.get(reaction_id[: -len(REVERSE_SUFFIX)])
        genes = genes or set()
        for gene in genes:
            go_terms.update(self.gene_to_go.get(gene, set()))

        return go_terms

    def get_go_to_reactions_mapping(
        self,
        reactions: set[str] | None = None,
    ) -> dict[str, set[str]]:
        """Build mapping from GO terms to reactions.

        Parameters
        ----------
        reactions : set, optional
            Limit to these reactions. If None, use all model reactions.

        Returns
        -------
        dict
            Mapping of GO term IDs to reaction IDs.
        """
        if reactions is None:
            reactions = set(self.reaction_to_genes.keys())

        go_to_reactions: dict[str, set[str]] = {}

        for rxn_id in reactions:
            go_terms = self.get_reaction_go_terms(rxn_id)
            for go_term in go_terms:
                if go_term not in go_to_reactions:
                    go_to_reactions[go_term] = set()
                go_to_reactions[go_term].add(rxn_id)

        return go_to_reactions

    def enrich_reactions(
        self,
        significant_reactions: set[str],
        background_reactions: set[str] | None = None,
        min_genes: int = 3,
        namespace: str | None = None,
    ) -> pd.DataFrame:
        """Perform GO enrichment analysis on a set of reactions.

        Parameters
        ----------
        significant_reactions : set
            Set of significant reaction IDs.
        background_reactions : set, optional
            Background reaction set. If None, uses all model reactions
            with GO annotations.
        min_genes : int
            Minimum number of *reactions* (not genes; name kept for backward
            compatibility) annotated to a GO term for it to be tested.
        namespace : str, optional
            Filter by GO namespace: 'BP' (biological process),
            'MF' (molecular function), 'CC' (cellular component).
            If None, include all.

        Returns
        -------
        pd.DataFrame
            Enrichment results sorted by p-value.

        Notes
        -----
        Reactions, not genes, are the units, and the two COMPASS directions of a
        reaction are counted once. Fisher's test still assumes reactions are
        independent, which they are not (shared GPRs, coupled fluxes), so
        p-values are anti-conservative: use them to rank pathways, not as
        calibrated error rates.
        """
        # Set background
        if background_reactions is None:
            background_reactions = set(self.reaction_to_genes.keys())

        # One unit per reaction (fold <id>_neg onto <id>)
        universe = set(background_reactions)
        background_reactions = _collapse_directions(universe, universe)
        significant_reactions = (
            _collapse_directions(set(significant_reactions), universe)
            & background_reactions
        )

        # Get GO-to-reactions mapping for background
        go_to_reactions = self.get_go_to_reactions_mapping(background_reactions)

        # Filter by namespace if specified
        if namespace:
            go_to_reactions = {
                go: rxns
                for go, rxns in go_to_reactions.items()
                if self.term_namespaces.get(go) == namespace
            }

        results = []
        for go_term, go_reactions in go_to_reactions.items():
            # Skip terms with too few reactions
            if len(go_reactions) < min_genes:
                continue

            # Fisher's exact test
            # Contingency table:
            #                    In GO term  | Not in GO term
            # Significant      |     a       |      b
            # Not Significant  |     c       |      d

            a = len(significant_reactions & go_reactions)
            b = len(significant_reactions - go_reactions)
            c = len(go_reactions - significant_reactions)
            d = len(background_reactions - significant_reactions - go_reactions)

            # Terms with a == 0 are still tests: they must count towards the
            # FDR correction (p = 1), and are dropped from the output afterwards.
            _, pval = stats.fisher_exact([[a, b], [c, d]], alternative="greater")

            # Fold enrichment
            n_sig = len(significant_reactions)
            n_go = len(go_reactions)
            n_bg = len(background_reactions)
            expected = n_sig * n_go / n_bg
            fold_enrichment = a / expected if expected > 0 else 0

            go_name = self.term_names.get(go_term, "")
            go_namespace = self.term_namespaces.get(go_term, "")

            results.append(
                {
                    "go_term": go_term,
                    "go_name": go_name,
                    "namespace": go_namespace,
                    "n_sig_in_term": a,
                    "n_term_total": len(go_reactions),
                    "n_sig_total": len(significant_reactions),
                    "n_background": len(background_reactions),
                    "fold_enrichment": fold_enrichment,
                    "pvalue": pval,
                    "reactions": ",".join(sorted(significant_reactions & go_reactions)),
                }
            )

        results_df = pd.DataFrame(results)

        if len(results_df) > 0:
            padj = adjust_pvalues(results_df["pvalue"], method="fdr_bh")
            results_df["padj"] = padj
            results_df = results_df[results_df["n_sig_in_term"] > 0]
            results_df = results_df.sort_values("pvalue")

        return results_df.reset_index(drop=True)

    def enrich_from_differential(
        self,
        differential_results: pd.DataFrame,
        pvalue_threshold: float = 0.05,
        use_adjusted: bool = True,
        direction: Literal["both", "up", "down"] = "both",
        **kwargs,
    ) -> pd.DataFrame:
        """Perform GO enrichment using differential analysis results.

        Parameters
        ----------
        differential_results : pd.DataFrame
            Results from DifferentialAnalysis.compare_groups().
        pvalue_threshold : float
            P-value threshold for significance.
        use_adjusted : bool
            Use adjusted p-values (padj_bh) if True, else use raw pvalue.
        direction : {"both", "up", "down"}
            Restrict the significant set to reactions with a positive ("up",
            higher in group1) or negative ("down") effect. "both" pools them,
            which can hide pathways where reactions move in opposite directions.
        **kwargs
            Additional arguments passed to enrich_reactions().

        Returns
        -------
        pd.DataFrame
            GO enrichment results.
        """
        use_padj = use_adjusted and "padj_bh" in differential_results.columns
        pval_col = "padj_bh" if use_padj else "pvalue"

        sig_mask = _significant_mask(
            differential_results, pval_col, pvalue_threshold, direction
        )
        significant = set(differential_results[sig_mask]["reaction"])
        background = set(differential_results["reaction"])

        return self.enrich_reactions(significant, background, **kwargs)


@dataclass
class GODag:
    """Gene Ontology graph: parents per term plus names / namespaces.

    Build with :func:`load_go_obo`. Edges are ``is_a`` and ``part_of``, the
    relations along which annotations propagate.
    """

    parents: dict[str, set[str]] = field(default_factory=dict)
    names: dict[str, str] = field(default_factory=dict)
    namespaces: dict[str, str] = field(default_factory=dict)
    alt_ids: dict[str, str] = field(default_factory=dict)
    _ancestors: dict[str, frozenset[str]] = field(
        default_factory=dict, repr=False, compare=False
    )

    def ancestors(self, term: str) -> frozenset[str]:
        """All ancestors of ``term`` (excluding itself)."""
        term = self.alt_ids.get(term, term)
        cached = self._ancestors.get(term)
        if cached is not None:
            return cached
        seen: set[str] = set()
        stack = list(self.parents.get(term, ()))
        while stack:
            parent = stack.pop()
            if parent in seen:
                continue
            seen.add(parent)
            stack.extend(self.parents.get(parent, ()))
        result = frozenset(seen)
        self._ancestors[term] = result
        return result


def load_go_obo(obo_path: str | Path) -> GODag:
    """Parse a GO OBO file (e.g. ``go-basic.obo``) into a :class:`GODag`.

    Obsolete terms are skipped; ``alt_id`` entries are mapped to their
    primary ID. Only ``is_a`` and ``relationship: part_of`` edges are kept.
    """
    dag = GODag()
    term: dict[str, list[str]] | None = None

    def flush(stanza: dict[str, list[str]] | None) -> None:
        if not stanza or "id" not in stanza or stanza.get("is_obsolete") == ["true"]:
            return
        go_id = stanza["id"][0]
        dag.names[go_id] = stanza.get("name", [""])[0]
        namespace = stanza.get("namespace", [""])[0]
        dag.namespaces[go_id] = GO_NAMESPACES.get(namespace, namespace)
        parents = {v.split("!")[0].strip() for v in stanza.get("is_a", [])}
        for rel in stanza.get("relationship", []):
            rel_type, _, target = rel.partition(" ")
            if rel_type in PROPAGATING_RELATIONS:
                parents.add(target.split("!")[0].strip())
        dag.parents[go_id] = parents
        for alt in stanza.get("alt_id", []):
            dag.alt_ids[alt] = go_id

    with open(obo_path) as f:
        for raw in f:
            line = raw.strip()
            if line.startswith("["):
                flush(term)
                term = {} if line == "[Term]" else None
            elif term is not None and ": " in line:
                key, _, value = line.partition(": ")
                term.setdefault(key, []).append(value)
    flush(term)
    logger.info(f"Loaded {len(dag.parents)} GO terms from {obo_path}")
    return dag


def load_go_annotations_from_gaf(gaf_path: str) -> pd.DataFrame:
    """Load GO annotations from a GAF (Gene Association Format) file.

    Parameters
    ----------
    gaf_path : str
        Path to the GAF file.

    Returns
    -------
    pd.DataFrame
        DataFrame with columns: gene_id (symbol), db_object_id, go_term,
        go_name, namespace. ``NOT``-qualified annotations are excluded.
        Annotations are direct; pass a :class:`GODag` to
        :class:`GOEnrichmentAnalyzer` to propagate them to ancestor terms.

    Notes
    -----
    GAF format specification: http://geneontology.org/docs/go-annotation-file-gaf-format-2.2/
    """
    rows = []
    n_not = 0

    with open(gaf_path) as f:
        for line in f:
            if line.startswith("!"):
                continue  # Skip header lines

            parts = line.strip().split("\t")
            if len(parts) < 15:
                continue

            qualifiers = parts[3].split("|")
            if "NOT" in qualifiers:
                n_not += 1  # explicit negative annotation: gene lacks the term
                continue

            gene_id = parts[2]  # DB Object Symbol
            go_term = parts[4]  # GO ID
            namespace_code = parts[8]  # Aspect (F, P, C)

            namespace_map = {"F": "MF", "P": "BP", "C": "CC"}
            namespace = namespace_map.get(namespace_code, namespace_code)

            rows.append(
                {
                    "gene_id": gene_id,
                    "db_object_id": parts[1],  # e.g. UniProtKB / MGI ID
                    "go_term": go_term,
                    "go_name": "",  # GAF doesn't include names (see load_go_obo)
                    "namespace": namespace,
                }
            )

    if n_not:
        logger.info(f"Skipped {n_not} NOT-qualified (negative) GO annotations")
    return pd.DataFrame(
        rows, columns=["gene_id", "db_object_id", "go_term", "go_name", "namespace"]
    )


def create_go_annotations_from_dict(
    gene_to_go: dict[str, list[tuple[str, str, str]]],
) -> pd.DataFrame:
    """Create GO annotations DataFrame from a dictionary.

    Parameters
    ----------
    gene_to_go : dict
        Mapping of gene_id to list of (go_term, go_name, namespace) tuples.

    Returns
    -------
    pd.DataFrame
        DataFrame with columns: gene_id, go_term, go_name, namespace.

    Example
    -------
    >>> gene_to_go = {
    ...     'gene1': [
    ...         ('GO:0006096', 'glycolytic process', 'BP'),
    ...         ('GO:0005737', 'cytoplasm', 'CC'),
    ...     ],
    ...     'gene2': [
    ...         ('GO:0006096', 'glycolytic process', 'BP'),
    ...     ],
    ... }
    >>> go_df = create_go_annotations_from_dict(gene_to_go)
    """
    rows = []
    for gene_id, go_terms in gene_to_go.items():
        for go_term, go_name, namespace in go_terms:
            rows.append(
                {
                    "gene_id": gene_id,
                    "go_term": go_term,
                    "go_name": go_name,
                    "namespace": namespace,
                }
            )

    return pd.DataFrame(rows)


def subsystem_enrichment(
    significant_reactions: list[str] | set[str],
    background: list[str] | set[str],
    subsystem_mapping: dict[str, list[str]],
) -> pd.DataFrame:
    """Perform subsystem enrichment analysis using Fisher's exact test.

    This is a standalone function for enrichment analysis that doesn't
    require reaction scores or a full model object.

    Parameters
    ----------
    significant_reactions : list or set
        List of significant reaction IDs.
    background : list or set
        List of all reaction IDs (background set).
    subsystem_mapping : dict
        Mapping of subsystem names to lists of reaction IDs.

    Returns
    -------
    pd.DataFrame
        Enrichment results with columns: pathway, n_sig_in_pathway,
        n_pathway_total, n_sig_total, n_background, fold_enrichment,
        pvalue, padj.

    Notes
    -----
    Reactions, not genes, are the units, and the two COMPASS directions of a
    reaction are counted once. Fisher's test still assumes reactions are
    independent, which they are not (shared GPRs, coupled fluxes), so
    p-values are anti-conservative: use them to rank pathways, not as
    calibrated error rates.

    Example
    -------
    >>> sig_reactions = ["R1", "R2", "R3"]
    >>> background = ["R1", "R2", "R3", "R4", "R5", "R6"]
    >>> subsystem_map = {"Glycolysis": ["R1", "R2"], "TCA": ["R3", "R4"]}
    >>> results = subsystem_enrichment(sig_reactions, background, subsystem_map)
    """
    universe = set(background)
    sig_reactions = _collapse_directions(set(significant_reactions), universe)
    bg_reactions = _collapse_directions(universe, universe)

    if len(bg_reactions) == 0:
        raise ValueError("Background reaction set cannot be empty")

    results = []

    for pathway, reactions in subsystem_mapping.items():
        pathway_reactions = _collapse_directions(set(reactions), universe)
        pathway_reactions &= bg_reactions

        if len(pathway_reactions) == 0:
            continue

        # Contingency table
        a = len(sig_reactions & pathway_reactions)
        b = len(sig_reactions - pathway_reactions)
        c = len(pathway_reactions - sig_reactions)
        d = len(bg_reactions - sig_reactions - pathway_reactions)

        # Fisher's exact test (one-sided, greater)
        _, pval = stats.fisher_exact([[a, b], [c, d]], alternative="greater")

        # Fold enrichment
        expected = len(sig_reactions) * len(pathway_reactions) / len(bg_reactions)
        fold_enrichment = a / expected if expected > 0 else 0

        results.append(
            {
                "pathway": pathway,
                "n_sig_in_pathway": a,
                "n_pathway_total": len(pathway_reactions),
                "n_sig_total": len(sig_reactions),
                "n_background": len(bg_reactions),
                "fold_enrichment": fold_enrichment,
                "pvalue": pval,
            }
        )

    results_df = pd.DataFrame(results)

    if len(results_df) > 0:
        padj = adjust_pvalues(results_df["pvalue"], method="fdr_bh")
        results_df["padj"] = padj
        results_df = results_df.sort_values("pvalue")

    return results_df.reset_index(drop=True)
