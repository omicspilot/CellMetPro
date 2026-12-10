"""Map expression gene identifiers onto a model's gene namespace.

COMPASS matches expression rows to model genes by exact identifier. When the
data and the model use different namespaces (human data on Mouse-GEM, symbols
on an Ensembl model) the identifiers must be translated first, e.g. with an
ortholog table from Ensembl BioMart or HCOP. No table is bundled: pass one.

Expression is assumed to be on a linear scale, so many-to-one mappings are
summed (consistent with COMPASS's OR = sum rule for isozymes) and
one-to-many mappings copy the source row to every target.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)


def load_gene_map(
    path: str | Path,
    source_col: str | None = None,
    target_col: str | None = None,
) -> pd.Series:
    """Load a two-column identifier mapping (source -> target).

    Parameters
    ----------
    path : str or Path
        CSV/TSV file (``.tsv``/``.txt`` read as tab-separated).
    source_col, target_col : str, optional
        Column names; default to the first and second columns.

    Returns
    -------
    pd.Series
        Target identifiers indexed by source identifier (may repeat on both
        sides), with empty / missing rows removed.
    """
    sep = "\t" if str(path).endswith((".tsv", ".txt")) else ","
    table = pd.read_csv(path, sep=sep, dtype=str)
    if table.shape[1] < 2:
        raise ValueError(f"Gene map {path} needs two columns (source, target)")
    source_col = source_col or table.columns[0]
    target_col = target_col or table.columns[1]
    table = table[[source_col, target_col]].dropna()
    table = table[(table[source_col] != "") & (table[target_col] != "")]
    return pd.Series(table[target_col].values, index=table[source_col].values)


def map_gene_ids(
    expression: pd.DataFrame,
    mapping: pd.Series | dict[str, str],
    min_mapped_fraction: float = 0.5,
) -> pd.DataFrame:
    """Translate expression row identifiers with a mapping table.

    Parameters
    ----------
    expression : pd.DataFrame
        Linear-scale expression (genes x cells).
    mapping : pd.Series or dict
        Source identifier -> target identifier. A Series may repeat index
        values (one-to-many).
    min_mapped_fraction : float
        Warn when fewer than this fraction of expression genes are mapped.

    Returns
    -------
    pd.DataFrame
        Expression indexed by target identifiers (unique), unmapped genes
        dropped, many-to-one sources summed.
    """
    if isinstance(mapping, dict):
        mapping = pd.Series(mapping)
    pairs = pd.DataFrame(
        {"source": mapping.index.astype(str), "target": mapping.values.astype(str)}
    ).drop_duplicates()
    pairs = pairs[pairs["source"].isin(expression.index.astype(str))]

    n_genes = expression.shape[0]
    n_mapped = pairs["source"].nunique()
    fraction = n_mapped / n_genes if n_genes else 0.0
    n_one_to_many = int((pairs.groupby("source").size() > 1).sum())
    n_many_to_one = int((pairs.groupby("target").size() > 1).sum())
    message = (
        f"Gene map: {n_mapped}/{n_genes} expression genes mapped ({fraction:.1%}) "
        f"to {pairs['target'].nunique()} targets; {n_one_to_many} one-to-many "
        f"sources copied, {n_many_to_one} many-to-one targets summed"
    )
    if fraction < min_mapped_fraction:
        logger.warning(f"{message}. Check the map's direction and identifier type.")
    else:
        logger.info(message)
    if pairs.empty:
        raise ValueError(
            "No expression gene names were found in the gene map's source column"
        )

    expr = expression.copy()
    expr.index = expr.index.astype(str)
    expr = expr.groupby(level=0).sum()  # duplicated source rows
    mapped = expr.loc[pairs["source"].values]
    mapped.index = pd.Index(pairs["target"].values)
    return mapped.groupby(level=0).sum()
