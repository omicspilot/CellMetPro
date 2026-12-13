"""COMPASS algorithm implementation for metabolic scoring.

COMPASS (Characterizing Cell states through metabolic Profiling of the
Transcriptome) integrates scRNA-seq data with genome-scale metabolic
models to infer metabolic activity at single-cell resolution.

This implementation uses COBRApy/optlang and follows the reference
implementation (YosefLab/Compass):

1. **Reaction expression** — GPR rules are evaluated on *linear-scale*
   normalized expression (AND = min, OR = sum). Reactions without a GPR,
   and AND-clauses with a missing gene, have undefined expression.
2. **Penalties** — ``E = log2(expr + 1)`` (undefined → 0) and
   ``penalty = (1 - λ) / (1 + E) + λ / (1 + E_neighbors)``. Penalties are
   absolute (not rescaled per dataset); reactions without expression
   evidence get the maximum penalty of 1.
3. **Scores** — every reaction is split into a forward (``<id>``) and a
   reverse (``<id>_neg``) direction. For each direction that can carry flux:
   maximize its flux, constrain it to ``β × max`` and minimize the total
   penalty ``Σ penalty_r × (v_r⁺ + v_r⁻)`` over *all* reactions.
   The score is that minimum: **higher = less consistent with expression**.
4. Directions that cannot carry flux (blocked) or whose LP fails are NaN.
   (The reference implementation reports 0 for blocked reactions, which
   would read as "maximally consistent".)

References:
    Wagner et al. (2021) "Metabolic modeling of single Th17 cells reveals
    regulators of autoimmunity" Cell.
"""

from __future__ import annotations

import logging
import re
import warnings
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Literal, NamedTuple

import numpy as np
import pandas as pd
from scipy.sparse import issparse

from .progress import (
    STEP_CELLS,
    STEP_EXCHANGE,
    STEP_MAX_FLUXES,
    ProgressCallback,
    ProgressEvent,
    RichProgress,
    close_progress,
    null_progress,
)

if TYPE_CHECKING:
    import anndata as ad
    import cobra

logger = logging.getLogger(__name__)

# COMPASS algorithm constants
BETA = 0.95  # Fraction of maximum flux to maintain during optimization
EXCHANGE_LIMIT = 1000.0  # Maximum flux for exchange reactions
REVERSE_SUFFIX = "_neg"  # Score ID suffix for the reverse direction
BLOCKED_TOL = 1e-9  # Max flux below this means the direction is blocked
PCA_COMPONENTS = 20  # As in the reference penalty smoothing
LOW_MATCH_RATE = 0.5  # Warn when fewer model genes than this are found


@dataclass
class CompassConfig:
    """Configuration for COMPASS algorithm.

    Attributes
    ----------
    beta : float
        Fraction of maximum flux to maintain (default: 0.95).
    exchange_limit : float
        Exchange (boundary) reaction bounds are clamped to
        ``[-exchange_limit, exchange_limit]`` before scoring.
    and_function : str
        Function for AND operations in GPR: 'min', 'mean', 'median'.
        'min' propagates missing genes (a missing subunit makes the reaction
        expression undefined); 'mean'/'median' treat missing genes as zero.
    or_function : str
        Function for OR operations in GPR: 'max', 'sum', 'mean'.
        Missing isozymes are ignored for 'max'/'sum' and count as zero for
        'mean'.
    lambda_penalty : float
        Weight for neighborhood penalty smoothing (0 to 1).
    n_neighbors : int
        Number of neighbors for KNN-based penalty smoothing.
    n_processes : int
        Number of parallel processes for computation.
    solver : str
        LP solver: ``"auto"`` (default: HiGHS if installed, else GLPK),
        ``"highs"`` (alias of optlang's ``"hybrid"`` interface), ``"glpk"``,
        ``"cplex"``, ``"gurobi"``, ... Results are solver-independent; HiGHS
        is ~8x faster than GLPK on genome-scale models.
    select_subsystems : list of str, optional
        Score only reactions in these subsystems (case-insensitive). The LP
        still uses the whole model; this only reduces the number of LPs.
        Default: score every reaction (reference COMPASS behaviour).
    select_reactions : list of str, optional
        Score only these reaction IDs (combined with ``select_subsystems``
        as a union).
    gene_id_source : str
        Model gene field matched against expression gene names: 'id', 'name',
        an annotation key (e.g. 'hgnc.symbol', 'ncbigene', 'ensembl'), or
        'auto' (default) to use whichever matches the most genes.
    batch_size : int
        Number of cells per logged batch in sequential mode (0 = one batch).
    cache_max_fluxes : bool
        Deprecated, no effect: max fluxes are cell-independent and always
        computed once.
    precompute_gpr : bool
        Deprecated, no effect: GPR rules are always parsed once.
    show_progress : bool
        Show terminal progress bars when no ``progress`` callback is given
        to :class:`CompassScorer`.
    """

    beta: float = BETA
    exchange_limit: float = EXCHANGE_LIMIT
    and_function: Literal["min", "mean", "median"] = "min"
    or_function: Literal["max", "sum", "mean"] = "sum"
    lambda_penalty: float = 0.0
    n_neighbors: int = 30
    n_processes: int = 1
    solver: str = "auto"
    gene_id_source: str = "auto"
    select_subsystems: list[str] | None = None
    select_reactions: list[str] | None = None
    batch_size: int = 100
    cache_max_fluxes: bool = True
    precompute_gpr: bool = True
    show_progress: bool = True

    def __post_init__(self) -> None:
        if not 0.0 < self.beta <= 1.0:
            raise ValueError(f"beta must be in (0, 1], got {self.beta}")
        if not 0.0 <= self.lambda_penalty <= 1.0:
            raise ValueError(
                f"lambda_penalty must be in [0, 1], got {self.lambda_penalty}"
            )
        if self.exchange_limit <= 0:
            raise ValueError(
                f"exchange_limit must be positive, got {self.exchange_limit}"
            )


# ---------------------------------------------------------------------------
# Solver selection
# ---------------------------------------------------------------------------

# cobra/optlang interface name -> key in optlang.available_solvers
SOLVER_BACKENDS = {
    "hybrid": "HIGHS",  # HiGHS for LPs (optlang also needs osqp for this interface)
    "glpk": "GLPK",
    "cplex": "CPLEX",
    "gurobi": "GUROBI",
    "mosek": "MOSEK",
    "scipy": "SCIPY",
}
SOLVER_ALIASES = {"highs": "hybrid", "highspy": "hybrid"}
AUTO_SOLVER_ORDER = ("hybrid", "glpk")


def resolve_solver(name: str) -> str:
    """Translate a solver choice into an installed cobra solver interface.

    ``"auto"`` picks the first available of HiGHS and GLPK. An explicit
    choice must be installed, otherwise a ``ValueError`` lists the options.
    """
    import optlang

    available = {
        interface
        for interface, key in SOLVER_BACKENDS.items()
        if optlang.available_solvers.get(key)
    }
    choice = name.lower()
    if choice == "auto":
        for interface in AUTO_SOLVER_ORDER:
            if interface in available:
                if interface != "hybrid":
                    logger.warning(
                        "HiGHS not available (pip install highspy osqp); using "
                        "GLPK, which is ~8x slower on genome-scale models"
                    )
                return interface
        raise ValueError("No LP solver available: install highspy and osqp")
    choice = SOLVER_ALIASES.get(choice, choice)
    if choice not in available:
        raise ValueError(
            f"Solver '{name}' is not installed. Available: "
            f"{sorted(available) or 'none'} (use 'auto', 'highs' or 'glpk')"
        )
    return choice


# ---------------------------------------------------------------------------
# GPR parsing and evaluation
# ---------------------------------------------------------------------------


def _nan_as_zero(func: Callable) -> Callable:
    """Wrap an aggregation so that missing (NaN) values count as zero."""

    def wrapped(values: np.ndarray, axis: int = 0) -> np.ndarray:
        return np.asarray(func(np.nan_to_num(values, nan=0.0), axis=axis))

    return wrapped


def _nansum_keep_all_nan(values: np.ndarray, axis: int = 0) -> np.ndarray:
    """Sum ignoring NaN; NaN only where every value is NaN."""
    total = np.nansum(values, axis=axis)
    return np.where(np.isnan(values).all(axis=axis), np.nan, total)


def _nanmax_quiet(values: np.ndarray, axis: int = 0) -> np.ndarray:
    """Max ignoring NaN, without the all-NaN RuntimeWarning."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.asarray(np.nanmax(values, axis=axis))


AND_FUNCTIONS: dict[str, Callable] = {
    "min": np.min,  # NaN-propagating, as in the reference implementation
    "mean": _nan_as_zero(np.mean),
    "median": _nan_as_zero(np.median),
}
OR_FUNCTIONS: dict[str, Callable] = {
    "sum": _nansum_keep_all_nan,
    "max": _nanmax_quiet,
    "mean": _nan_as_zero(np.mean),
}


class ParsedGPR:
    """Pre-parsed GPR rule for efficient vectorized evaluation.

    The rule is parsed once into a tree of ``("AND"|"OR", children)`` tuples
    with gene names as leaves; evaluation is vectorized across cells.
    Gene names are upper-cased (matching is case-insensitive).
    """

    __slots__ = ("rule", "genes", "tree")

    def __init__(self, rule: str) -> None:
        self.rule = rule.strip().upper() if rule else ""
        self.genes: list[str] = []
        self.tree: tuple | str | None = None
        if self.rule:
            self._parse()

    def _parse(self) -> None:
        cleaned = re.sub(r"\b(AND|OR)\b", " ", self.rule)
        cleaned = cleaned.replace("(", " ").replace(")", " ")
        self.genes = list(dict.fromkeys(cleaned.split()))
        self.tree = self._parse_rule(self.rule)

    def _parse_rule(self, rule: str) -> tuple | str:
        rule = rule.strip()

        # Remove matching outer parentheses
        while rule.startswith("(") and rule.endswith(")"):
            depth = 0
            matching = True
            for i, char in enumerate(rule[:-1]):
                if char == "(":
                    depth += 1
                elif char == ")":
                    depth -= 1
                if depth == 0 and i < len(rule) - 2:
                    matching = False
                    break
            if not matching:
                break
            rule = rule[1:-1].strip()

        # OR has the lowest precedence
        or_parts = self._split_at_operator(rule, " OR ")
        if len(or_parts) > 1:
            return ("OR", tuple(self._parse_rule(p) for p in or_parts))

        and_parts = self._split_at_operator(rule, " AND ")
        if len(and_parts) > 1:
            return ("AND", tuple(self._parse_rule(p) for p in and_parts))

        return rule.strip()

    @staticmethod
    def _split_at_operator(rule: str, operator: str) -> list[str]:
        """Split at a top-level operator, respecting parentheses."""
        parts = []
        current = ""
        depth = 0
        i = 0
        while i < len(rule):
            char = rule[i]
            if char == "(":
                depth += 1
                current += char
            elif char == ")":
                depth -= 1
                current += char
            elif depth == 0 and rule.startswith(operator, i):
                if current.strip():
                    parts.append(current.strip())
                current = ""
                i += len(operator) - 1
            else:
                current += char
            i += 1
        if current.strip():
            parts.append(current.strip())
        return parts if len(parts) > 1 else [rule]

    def evaluate(
        self,
        expression_matrix: np.ndarray,
        gene_to_idx: dict[str, int],
        and_func: Callable,
        or_func: Callable,
    ) -> np.ndarray:
        """Evaluate the rule for every cell.

        Parameters
        ----------
        expression_matrix : np.ndarray
            Expression matrix (genes x cells).
        gene_to_idx : dict
            Upper-case gene name → row index in ``expression_matrix``.
        and_func, or_func : callable
            Aggregations applied along axis 0 of the stacked child values.

        Returns
        -------
        np.ndarray
            Reaction expression per cell; NaN where undefined (no rule, or
            missing genes that the aggregation does not ignore).
        """
        n_cells = expression_matrix.shape[1]
        if self.tree is None:
            return np.full(n_cells, np.nan)
        return self._evaluate_tree(
            self.tree, expression_matrix, gene_to_idx, and_func, or_func
        )

    def _evaluate_tree(
        self,
        tree: tuple | str,
        expr: np.ndarray,
        gene_to_idx: dict[str, int],
        and_func: Callable,
        or_func: Callable,
    ) -> np.ndarray:
        if isinstance(tree, str):
            idx = gene_to_idx.get(tree)
            if idx is None:
                return np.full(expr.shape[1], np.nan)
            return np.asarray(expr[idx], dtype=float)

        op, children = tree
        if op == "OR":
            # Several model genes can resolve to one expression row (e.g.
            # Recon3D lists transcripts 26_AT1 / 26_AT2 of one gene): count
            # each measured gene once, or OR = sum would double it.
            seen: set[int] = set()
            unique = []
            for child in children:
                idx = gene_to_idx.get(child) if isinstance(child, str) else None
                if idx is not None:
                    if idx in seen:
                        continue
                    seen.add(idx)
                unique.append(child)
            children = tuple(unique)
        child_values = np.array(
            [
                self._evaluate_tree(c, expr, gene_to_idx, and_func, or_func)
                for c in children
            ]
        )
        func = or_func if op == "OR" else and_func
        return np.asarray(func(child_values, axis=0))


# ---------------------------------------------------------------------------
# LP helpers (module level so worker processes can use them)
# ---------------------------------------------------------------------------


class Direction(NamedTuple):
    """One scorable direction of a reaction."""

    score_id: str  # row label in the output
    reaction_id: str  # reaction in the model
    sign: int  # +1 forward, -1 reverse


def reaction_directions(reaction: cobra.Reaction) -> list[Direction]:
    """Directions a reaction's bounds allow (forward if ub > 0, reverse if lb < 0)."""
    directions = []
    if reaction.upper_bound > 0:
        directions.append(Direction(reaction.id, reaction.id, 1))
    if reaction.lower_bound < 0:
        directions.append(Direction(reaction.id + REVERSE_SUFFIX, reaction.id, -1))
    return directions


def _max_direction_flux(model: cobra.Model, direction: Direction) -> float:
    """Maximum flux a direction can carry (0 if blocked or infeasible)."""
    rxn = model.reactions.get_by_id(direction.reaction_id)
    with model:
        model.objective = model.problem.Objective(
            direction.sign * rxn.flux_expression, direction="max"
        )
        value = model.slim_optimize(error_value=np.nan)
    if not np.isfinite(value) or value < BLOCKED_TOL:
        return 0.0
    return float(value)


def _set_penalty_objective(model: cobra.Model, penalties: dict[str, float]) -> None:
    """Objective: minimize Σ penalty_r × (forward_r + reverse_r)."""
    from optlang.symbolics import Zero

    coefficients = {}
    for rxn in model.reactions:
        penalty = penalties.get(rxn.id)
        if penalty is None or not np.isfinite(penalty):
            continue
        coefficients[rxn.forward_variable] = penalty
        coefficients[rxn.reverse_variable] = penalty

    model.objective = model.problem.Objective(Zero, direction="min", sloppy=True)
    model.objective.set_linear_coefficients(coefficients)


def _score_cell(
    model: cobra.Model,
    penalties: dict[str, float],
    directions: list[Direction],
    max_fluxes: dict[str, float],
    beta: float,
) -> dict[str, float]:
    """COMPASS scores of one cell for the given directions.

    For each direction: force its flux to ``beta × max`` and return the
    minimum total penalty. Blocked directions and failed solves are NaN.
    """
    _set_penalty_objective(model, penalties)

    scores: dict[str, float] = {}
    for direction in directions:
        max_flux = max_fluxes.get(direction.score_id, 0.0)
        if max_flux < BLOCKED_TOL:
            scores[direction.score_id] = np.nan
            continue

        rxn = model.reactions.get_by_id(direction.reaction_id)
        target = beta * max_flux
        try:
            with model:
                if direction.sign > 0:
                    rxn.lower_bound = max(rxn.lower_bound, target)
                else:
                    rxn.upper_bound = min(rxn.upper_bound, -target)
                value = model.slim_optimize(error_value=np.nan)
        except Exception as exc:  # solver/bound errors must not abort the run
            logger.warning(f"Optimization failed for {direction.score_id}: {exc}")
            value = np.nan
        scores[direction.score_id] = float(value)

    return scores


def _score_batch_worker(
    model_json: str,
    solver: str,
    batch_penalties: dict[str, dict[str, float]],
    directions: list[Direction],
    max_fluxes: dict[str, float],
    beta: float,
) -> dict[str, dict[str, float]]:
    """Worker process: rebuild the model once, then score a batch of cells."""
    import cobra

    model = cobra.io.from_json(model_json)
    model.solver = solver
    return {
        cell: _score_cell(model, penalties, directions, max_fluxes, beta)
        for cell, penalties in batch_penalties.items()
    }


# ---------------------------------------------------------------------------
# Results and scorer
# ---------------------------------------------------------------------------


@dataclass
class CompassResult:
    """Results from COMPASS analysis.

    Attributes
    ----------
    reaction_penalties : pd.DataFrame
        Reaction penalties (reactions x cells), in [0, 1].
        Higher = less expression support.
    reaction_scores : pd.DataFrame
        COMPASS scores (reaction directions x cells): minimum total penalty
        needed to carry ``beta × max`` flux. Higher = less consistent with
        expression. Rows are ``<id>`` (forward) and ``<id>_neg`` (reverse);
        NaN for blocked directions or failed solves.
    uptake_scores : pd.DataFrame | None
        Metabolite uptake scores (metabolites x cells), same convention.
    secretion_scores : pd.DataFrame | None
        Metabolite secretion scores (metabolites x cells), same convention.
    config : CompassConfig
        Configuration used for the analysis.
    """

    reaction_penalties: pd.DataFrame
    reaction_scores: pd.DataFrame = field(default_factory=pd.DataFrame)
    uptake_scores: pd.DataFrame | None = None
    secretion_scores: pd.DataFrame | None = None
    config: CompassConfig = field(default_factory=CompassConfig)


class CompassScorer:
    """Compute metabolic reaction scores using the COMPASS algorithm.

    Parameters
    ----------
    model : cobra.Model
        A genome-scale metabolic model (GEM). It is copied, never modified.
    gene_expression : pd.DataFrame | ad.AnnData
        **Linear-scale** normalized expression (e.g. CP10k/TPM, not
        log-transformed). DataFrame: genes x cells; AnnData: cells x genes.
    config : CompassConfig, optional
        Configuration parameters for the algorithm.
    progress : callable, optional
        Called with a :class:`~cellmetpro.core.progress.ProgressEvent` as
        work advances (steps ``"max_fluxes"``, ``"cells"``, ``"exchange"``),
        in this process only. Exceptions it raises stop the run. Default:
        terminal bars if ``config.show_progress``, else nothing.

    Examples
    --------
    >>> import cobra
    >>> from cellmetpro.core.compass import CompassScorer
    >>> model = cobra.io.read_sbml_model("model.xml")
    >>> expression = pd.read_csv("expression_cp10k.csv", index_col=0)
    >>> result = CompassScorer(model, expression).score()
    >>> print(result.reaction_scores.head())
    """

    def __init__(
        self,
        model: cobra.Model,
        gene_expression: pd.DataFrame | ad.AnnData,
        config: CompassConfig | None = None,
        progress: ProgressCallback | None = None,
    ) -> None:
        self.config = config or CompassConfig()
        # A runtime concern, not science: kept out of CompassConfig, which is
        # serialized with the results.
        self._owns_progress = progress is None and self.config.show_progress
        self._progress: ProgressCallback = (
            progress
            if progress is not None
            else RichProgress() if self.config.show_progress else null_progress
        )
        if not self.config.cache_max_fluxes or not self.config.precompute_gpr:
            warnings.warn(
                "CompassConfig.cache_max_fluxes and precompute_gpr are deprecated "
                "and have no effect.",
                DeprecationWarning,
                stacklevel=2,
            )

        self.solver: str = resolve_solver(self.config.solver)
        self.model = self._prepare_model(model)
        self.gene_expression = self._process_expression_input(gene_expression)
        self._validate_expression_scale()
        self.cell_names = list(self.gene_expression.columns)
        self.gene_names = list(self.gene_expression.index)

        self._reaction_penalties: pd.DataFrame | None = None
        self._reaction_scores: pd.DataFrame | None = None
        self._max_flux_cache: dict[str, float] = {}
        self._missing_genes: set[str] = set()

        self._parsed_gprs: dict[str, ParsedGPR] = {
            rxn.id: ParsedGPR(rxn.gene_reaction_rule)
            for rxn in self.model.reactions
            if rxn.gene_reaction_rule
        }
        self.gene_id_source: str = self.config.gene_id_source
        self._gene_to_idx: dict[str, int] = self._build_gene_index()

    # -- gene identifiers ---------------------------------------------------

    @staticmethod
    def _gene_identifiers(gene: cobra.Gene, source: str) -> list[str]:
        """Identifiers of a model gene from one source (id, name, annotation key)."""
        if source == "id":
            values: object = gene.id
        elif source == "name":
            values = gene.name
        else:
            values = gene.annotation.get(source, [])
        if isinstance(values, str):
            values = [values]
        return [str(v) for v in values if v]  # type: ignore[attr-defined]

    def _build_gene_index(self) -> dict[str, int]:
        """Map model gene IDs (as written in GPR rules) to expression rows.

        Expression names are matched case-insensitively against the model
        genes' ``id``, ``name`` or an annotation field (e.g. ``hgnc.symbol``,
        ``ncbigene``, ``ensembl``). With ``gene_id_source="auto"`` the source
        matching the most model genes is used. This does not map between
        species: a warning is emitted when matches are mostly case-only.
        """
        expression_rows: dict[str, int] = {}
        expression_names = list(self.gene_expression.index.astype(str))
        for i, name in enumerate(expression_names):
            expression_rows.setdefault(name.upper(), i)  # first occurrence wins

        genes = list(self.model.genes)
        case_only: dict[str, int] = {}

        def index_for(source: str) -> dict[str, int]:
            index = {}
            n_case_only = 0
            for gene in genes:
                for identifier in self._gene_identifiers(gene, source):
                    row = expression_rows.get(identifier.upper())
                    if row is not None:
                        index[gene.id.upper()] = row
                        n_case_only += expression_names[row] != identifier
                        break
            case_only[source] = n_case_only
            return index

        source = self.config.gene_id_source
        if source != "auto":
            index = index_for(source)
            self._warn_case_only_matches(len(index), case_only[source])
            return index

        annotation_keys = sorted(
            {key for gene in genes for key in gene.annotation if key != "sbo"}
        )
        candidates = {c: index_for(c) for c in ["id", "name", *annotation_keys]}
        best = max(candidates, key=lambda c: len(candidates[c]))  # ties → "id"
        self.gene_id_source = best
        if best != "id":
            logger.info(
                f"Matched expression gene names to model genes via '{best}' "
                f"({len(candidates[best])} genes; 'id' matched "
                f"{len(candidates['id'])})"
            )
        self._warn_case_only_matches(len(candidates[best]), case_only[best])
        return candidates[best]

    @staticmethod
    def _warn_case_only_matches(n_matched: int, n_case_only: int) -> None:
        """Warn when most matches differ in case only (likely species mismatch).

        Within one species and namespace identifiers match exactly. Human
        symbols (``ACTB``) on a mouse model (``Actb``) match only because
        matching ignores case, and orthologs with different symbols
        (``TP53`` / ``Trp53``) are silently lost.
        """
        if n_matched >= 20 and n_case_only > 0.8 * n_matched:
            warnings.warn(
                f"{n_case_only}/{n_matched} matched genes differ from the model "
                f"only in letter case (e.g. human symbols on a mouse model). "
                f"Case-insensitive matching is not orthology: map the genes "
                f"first (cellmetpro.core.map_gene_ids / `run --gene-map`).",
                UserWarning,
                stacklevel=4,
            )

    # -- input handling -----------------------------------------------------

    def _prepare_model(self, model: cobra.Model) -> cobra.Model:
        """Copy the model, set the solver and clamp exchange bounds."""
        prepared = model.copy()
        prepared.solver = self.solver
        limit = self.config.exchange_limit
        for rxn in prepared.boundary:
            rxn.bounds = (max(rxn.lower_bound, -limit), min(rxn.upper_bound, limit))
        return prepared

    @staticmethod
    def _process_expression_input(expr: pd.DataFrame | ad.AnnData) -> pd.DataFrame:
        """Convert expression input to a genes x cells float DataFrame."""
        try:
            import anndata as ad

            if isinstance(expr, ad.AnnData):
                data = expr.X.toarray().T if issparse(expr.X) else np.asarray(expr.X).T
                return pd.DataFrame(
                    data, index=expr.var_names, columns=expr.obs_names, dtype=float
                )
        except ImportError:
            pass

        if isinstance(expr, pd.DataFrame):
            return expr.astype(float)

        raise TypeError(
            f"gene_expression must be pd.DataFrame or AnnData, got {type(expr)}"
        )

    def _validate_expression_scale(self) -> None:
        """Reject negative input; warn on input that looks log-transformed."""
        values = self.gene_expression.to_numpy()
        finite = values[np.isfinite(values)]
        if finite.size == 0:
            return
        if finite.min() < 0:
            raise ValueError(
                "Expression contains negative values (scaled / z-scored data?). "
                "COMPASS needs non-negative, linear-scale normalized expression "
                "(e.g. CP10k without log)."
            )
        is_fractional = not np.allclose(finite, np.round(finite))
        if finite.max() <= 20 and is_fractional:
            warnings.warn(
                "Expression looks log-transformed (max <= 20, non-integer). "
                "COMPASS applies log2(x + 1) itself and expects linear-scale "
                "normalized values; use np.expm1 to undo a log1p transform.",
                UserWarning,
                stacklevel=3,
            )

    # -- penalties ----------------------------------------------------------

    @property
    def reaction_penalties(self) -> pd.DataFrame:
        """Reaction penalties (computed on first access)."""
        if self._reaction_penalties is None:
            self._reaction_penalties = self.compute_reaction_penalties()
        return self._reaction_penalties

    @property
    def reaction_scores(self) -> pd.DataFrame:
        """Reaction scores (computed on first access)."""
        if self._reaction_scores is None:
            self._reaction_scores = self.score().reaction_scores
        return self._reaction_scores

    def compute_reaction_expression(self) -> pd.DataFrame:
        """Evaluate GPR rules for every model reaction.

        Returns
        -------
        pd.DataFrame
            Reaction expression (reactions x cells), linear scale. NaN where
            undefined: reactions without a GPR, or missing genes the AND/OR
            functions do not ignore.
        """
        and_func = AND_FUNCTIONS[self.config.and_function]
        or_func = OR_FUNCTIONS[self.config.or_function]
        expr = np.nan_to_num(
            self.gene_expression.to_numpy(), nan=np.nan, posinf=np.inf, neginf=0.0
        )
        n_cells = expr.shape[1]

        rows = []
        model_genes: set[str] = set()
        for rxn in self.model.reactions:
            parsed = self._parsed_gprs.get(rxn.id)
            if parsed is None:
                rows.append(np.full(n_cells, np.nan))
                continue
            model_genes.update(parsed.genes)
            rows.append(parsed.evaluate(expr, self._gene_to_idx, and_func, or_func))

        self._missing_genes = model_genes - self._gene_to_idx.keys()
        self._report_gene_match(model_genes)

        return pd.DataFrame(
            np.vstack(rows) if rows else np.empty((0, n_cells)),
            index=[rxn.id for rxn in self.model.reactions],
            columns=self.cell_names,
        )

    def _report_gene_match(self, model_genes: set[str]) -> None:
        if not model_genes:
            logger.warning("No reactions with GPR rules found in model")
            return
        n_found = len(model_genes) - len(self._missing_genes)
        rate = n_found / len(model_genes)
        message = (
            f"{n_found}/{len(model_genes)} model GPR genes ({rate:.1%}) found in "
            f"the expression data (matched via '{self.gene_id_source}')."
        )
        if rate < LOW_MATCH_RATE:
            warnings.warn(
                f"{message} Missing genes count as unexpressed, so scores will "
                f"be dominated by this mismatch. Check that gene identifiers "
                f"(symbols / Ensembl / Entrez) and species match the model, or "
                f"set CompassConfig.gene_id_source. "
                f"Missing examples: {sorted(self._missing_genes)[:5]}",
                UserWarning,
                stacklevel=4,
            )
        else:
            logger.info(message)

    def compute_reaction_penalties(self) -> pd.DataFrame:
        """Compute reaction penalties from gene expression.

        ``penalty = (1 - λ) / (1 + E) + λ / (1 + E_neighbors)`` with
        ``E = log2(reaction_expression + 1)`` and undefined expression set
        to 0, i.e. reactions without expression evidence get penalty 1.

        Returns
        -------
        pd.DataFrame
            Penalties (reactions x cells), in [0, 1], for every model reaction.
        """
        logger.info("Computing reaction penalties from gene expression...")
        reaction_expression = self.compute_reaction_expression()

        log_expr = np.log2(reaction_expression.to_numpy() + 1.0)
        log_expr = np.nan_to_num(log_expr, nan=0.0)  # +inf stays → penalty 0

        lam = self.config.lambda_penalty
        penalties = 1.0 / (1.0 + log_expr)
        if lam > 0:
            neighborhood = self._neighborhood_average(log_expr)
            penalties = (1 - lam) * penalties + lam / (1.0 + neighborhood)

        result = pd.DataFrame(
            penalties, index=reaction_expression.index, columns=self.cell_names
        )
        self._reaction_penalties = result
        return result

    def _neighborhood_average(self, log_expr: np.ndarray) -> np.ndarray:
        """Average reaction expression over each cell's KNN (excluding itself).

        Neighbors are found in PCA space of ``log2(gene_expression + 1)``,
        as in the reference implementation.
        """
        from sklearn.decomposition import PCA
        from sklearn.neighbors import NearestNeighbors

        n_cells = len(self.cell_names)
        if n_cells < 2:
            return log_expr

        cells_by_genes = np.log2(
            np.nan_to_num(self.gene_expression.to_numpy().T, posinf=0.0) + 1.0
        )
        n_components = min(PCA_COMPONENTS, *cells_by_genes.shape)
        coords = PCA(n_components=n_components, random_state=0).fit_transform(
            cells_by_genes
        )

        n_neighbors = min(self.config.n_neighbors, n_cells - 1)
        logger.info(
            f"Smoothing penalties with {n_neighbors} neighbors, "
            f"lambda={self.config.lambda_penalty}"
        )
        # kneighbors() without X excludes each point from its own neighbors
        _, indices = NearestNeighbors(n_neighbors=n_neighbors).fit(coords).kneighbors()
        return np.asarray(log_expr[:, indices].mean(axis=2))

    # -- optimization -------------------------------------------------------

    def _reaction_directions(self) -> list[Direction]:
        """Directions of the internal (non-boundary) reactions to score.

        All of them by default; restricted by ``select_subsystems`` /
        ``select_reactions`` when set.
        """
        selected = self._selected_reactions()
        return [
            d
            for rxn in self.model.reactions
            if not rxn.boundary and (selected is None or rxn.id in selected)
            for d in reaction_directions(rxn)
        ]

    def _selected_reactions(self) -> set[str] | None:
        """Reaction IDs chosen by the config, or None to score everything."""
        subsystems = self.config.select_subsystems
        reactions = self.config.select_reactions
        if not subsystems and not reactions:
            return None
        selected: set[str] = set()
        if subsystems:
            wanted = {s.strip().lower() for s in subsystems}
            selected |= {
                rxn.id
                for rxn in self.model.reactions
                if (rxn.subsystem or "").strip().lower() in wanted
            }
            found = {
                (rxn.subsystem or "").strip().lower() for rxn in self.model.reactions
            }
            unknown = sorted(wanted - found)
            if unknown:
                warnings.warn(
                    f"Subsystems not in the model: {unknown}", UserWarning, stacklevel=3
                )
        if reactions:
            missing = sorted(set(reactions) - {r.id for r in self.model.reactions})
            if missing:
                warnings.warn(
                    f"Reactions not in the model: {missing[:10]}",
                    UserWarning,
                    stacklevel=3,
                )
            selected |= set(reactions) - set(missing)
        if not selected:
            raise ValueError("select_subsystems / select_reactions match no reaction")
        logger.info(f"Scoring {len(selected)} selected reactions")
        return selected

    def _exchange_directions(
        self,
    ) -> tuple[list[str], dict[str, Direction], dict[str, Direction]]:
        """Exchanged metabolites and their allowed uptake / secretion directions.

        Returns
        -------
        tuple
            (metabolite IDs, metabolite → uptake direction,
            metabolite → secretion direction). A metabolite is missing from a
            mapping when the exchange bounds forbid that direction.
        """
        metabolites: list[str] = []
        uptake: dict[str, Direction] = {}
        secretion: dict[str, Direction] = {}
        for rxn in self.model.exchanges:
            if len(rxn.metabolites) != 1:
                continue
            met, coefficient = next(iter(rxn.metabolites.items()))
            if met.id in metabolites:
                logger.warning(
                    f"Metabolite {met.id} has several exchange reactions; "
                    f"scoring only the first one."
                )
                continue
            metabolites.append(met.id)
            # Forward flux of "met ->" exports the metabolite; of "-> met" imports
            secretion_sign = 1 if coefficient < 0 else -1
            for d in reaction_directions(rxn):
                target = secretion if d.sign == secretion_sign else uptake
                target[met.id] = d
        return metabolites, uptake, secretion

    def _precompute_max_fluxes(
        self, model: cobra.Model, directions: list[Direction]
    ) -> None:
        """Maximum flux of every direction (cell-independent, computed once)."""
        todo = [d for d in directions if d.score_id not in self._max_flux_cache]
        if not todo:
            return

        for i, d in enumerate(todo, 1):
            self._max_flux_cache[d.score_id] = _max_direction_flux(model, d)
            self._progress(ProgressEvent(STEP_MAX_FLUXES, i, len(todo)))

        n_blocked = sum(self._max_flux_cache[d.score_id] == 0.0 for d in todo)
        logger.info(f"Max fluxes: {len(todo)} directions, {n_blocked} blocked")

    def _run_lp(
        self,
        penalties: pd.DataFrame,
        directions: list[Direction],
        step: str = STEP_CELLS,
    ) -> pd.DataFrame:
        """Score ``directions`` for every cell; returns directions x cells.

        Progress is reported as ``"max_fluxes"`` then ``step`` (one unit per
        cell).
        """
        missing = set(self.cell_names) - set(penalties.columns)
        if missing:
            raise ValueError(f"Penalties are missing {len(missing)} cells")

        try:
            self._precompute_max_fluxes(self.model, directions)
            max_fluxes = {
                d.score_id: self._max_flux_cache[d.score_id] for d in directions
            }
            if self.config.n_processes > 1 and len(self.cell_names) > 1:
                scores = self._run_lp_parallel(penalties, directions, max_fluxes, step)
            else:
                scores = self._run_lp_sequential(
                    penalties, directions, max_fluxes, step
                )
        finally:
            if self._owns_progress:  # never close a caller's callback
                close_progress(self._progress)

        # Restore input cell order: parallel batches complete in arbitrary order
        index = [d.score_id for d in directions]
        return pd.DataFrame(scores, index=index).reindex(columns=self.cell_names)

    def _run_lp_sequential(
        self,
        penalties: pd.DataFrame,
        directions: list[Direction],
        max_fluxes: dict[str, float],
        step: str = STEP_CELLS,
    ) -> dict[str, dict[str, float]]:
        model = self.model.copy()
        scores: dict[str, dict[str, float]] = {}
        n_cells = len(self.cell_names)
        log_every = self.config.batch_size or n_cells

        for i, cell in enumerate(self.cell_names, 1):
            scores[cell] = _score_cell(
                model,
                penalties[cell].to_dict(),
                directions,
                max_fluxes,
                self.config.beta,
            )
            self._progress(ProgressEvent(step, i, n_cells))
            if i % log_every == 0 or i == n_cells:
                logger.info(f"Scored {i}/{n_cells} cells")
        return scores

    def _run_lp_parallel(
        self,
        penalties: pd.DataFrame,
        directions: list[Direction],
        max_fluxes: dict[str, float],
        step: str = STEP_CELLS,
    ) -> dict[str, dict[str, float]]:
        import cobra

        model_json = cobra.io.to_json(self.model)
        n_cells = len(self.cell_names)
        batch_size = max(1, n_cells // (self.config.n_processes * 4))
        batches = [
            self.cell_names[i : i + batch_size] for i in range(0, n_cells, batch_size)
        ]
        logger.info(
            f"Processing {n_cells} cells in {len(batches)} batches "
            f"using {self.config.n_processes} processes"
        )

        scores: dict[str, dict[str, float]] = {}
        nan_scores = {d.score_id: np.nan for d in directions}
        with ProcessPoolExecutor(max_workers=self.config.n_processes) as executor:
            futures = {
                executor.submit(
                    _score_batch_worker,
                    model_json,
                    self.solver,
                    {cell: penalties[cell].to_dict() for cell in batch},
                    directions,
                    max_fluxes,
                    self.config.beta,
                ): batch
                for batch in batches
            }

            # Progress is reported here, in the parent process, as batches
            # finish: the callback is never sent to workers (may not pickle).
            done = 0
            for future in as_completed(futures):
                batch = futures[future]
                try:
                    scores.update(future.result())
                except Exception as exc:
                    logger.error(f"Batch of {len(batch)} cells failed: {exc}")
                    scores.update({cell: dict(nan_scores) for cell in batch})
                done += len(batch)
                self._progress(ProgressEvent(step, done, n_cells))
        return scores

    def optimize_reactions(self, penalties: pd.DataFrame | None = None) -> pd.DataFrame:
        """Run the COMPASS optimization for every reaction direction.

        Parameters
        ----------
        penalties : pd.DataFrame, optional
            Reaction penalties. If None, computes them from expression.

        Returns
        -------
        pd.DataFrame
            Scores (directions x cells): ``<id>`` forward, ``<id>_neg`` reverse.
            Higher = less consistent with expression; NaN = blocked/failed.
        """
        if penalties is None:
            penalties = self.reaction_penalties
        logger.info("Running COMPASS optimization...")
        scores = self._run_lp(penalties, self._reaction_directions())
        logger.info("COMPASS optimization complete")
        return scores

    def _compute_exchange_scores(
        self, penalties: pd.DataFrame
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        """COMPASS uptake / secretion scores per exchanged metabolite.

        Same LP as for reactions, applied to the import and export direction
        of each exchange reaction. NaN where that direction is not allowed
        or is blocked.
        """
        logger.info("Computing exchange (uptake / secretion) scores...")
        metabolites, uptake, secretion = self._exchange_directions()
        directions = list(uptake.values()) + list(secretion.values())
        scores = self._run_lp(penalties, directions, step=STEP_EXCHANGE)

        def by_metabolite(mapping: dict[str, Direction]) -> pd.DataFrame:
            frame = scores.loc[[d.score_id for d in mapping.values()]]
            frame.index = pd.Index(list(mapping.keys()))
            return frame.reindex(metabolites)  # forbidden directions → NaN

        return by_metabolite(uptake), by_metabolite(secretion)

    def score(self, compute_exchange: bool = False) -> CompassResult:
        """Compute penalties, reaction scores and optionally exchange scores.

        Parameters
        ----------
        compute_exchange : bool, default=False
            If True, also compute uptake and secretion scores.

        Returns
        -------
        CompassResult
        """
        logger.info("Starting COMPASS analysis...")
        penalties = self.compute_reaction_penalties()
        scores = self.optimize_reactions(penalties)
        self._reaction_scores = scores

        uptake = secretion = None
        if compute_exchange:
            uptake, secretion = self._compute_exchange_scores(penalties)

        logger.info("COMPASS analysis complete")
        return CompassResult(
            reaction_penalties=penalties,
            reaction_scores=scores,
            uptake_scores=uptake,
            secretion_scores=secretion,
            config=replace(self.config, solver=self.solver),  # record the solver used
        )


def run_compass(
    model: cobra.Model,
    expression: pd.DataFrame | ad.AnnData,
    config: CompassConfig | None = None,
    compute_exchange: bool = False,
    progress: ProgressCallback | None = None,
) -> CompassResult:
    """Run COMPASS analysis on gene expression data.

    Parameters
    ----------
    model : cobra.Model
        Genome-scale metabolic model.
    expression : pd.DataFrame or AnnData
        Linear-scale normalized expression. DataFrame: genes x cells;
        AnnData: cells x genes.
    config : CompassConfig, optional
        Algorithm configuration.
    compute_exchange : bool, default=False
        Whether to compute exchange reaction scores.
    progress : callable, optional
        Receives :class:`~cellmetpro.core.progress.ProgressEvent` updates
        (see :mod:`cellmetpro.core.progress`). Default: terminal bars if
        ``config.show_progress``, else nothing.

    Returns
    -------
    CompassResult
        Complete COMPASS results.

    Examples
    --------
    >>> from cellmetpro.core.compass import run_compass
    >>> from cellmetpro.models import load_gem
    >>> model = load_gem("human")
    >>> result = run_compass(model, expression_cp10k)
    >>> print(result.reaction_scores.head())
    """
    scorer = CompassScorer(model, expression, config, progress=progress)
    return scorer.score(compute_exchange=compute_exchange)
