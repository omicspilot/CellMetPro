"""Core module for metabolic profiling computations.

This module contains the fundamental algorithms and utilities for:
- COMPASS algorithm implementation for metabolic scoring
- Flux Balance Analysis (FBA) utilities
- Data preprocessing and normalization
- Microclustering for efficient computation
- Caching for optimization results
"""

from .batch_correction import (
    center_batches,
    combat_correct,
    compute_integration_metrics,
    harmony_integrate,
    select_hvr,
)
from .cache import (
    CompassCache,
    MemoryCache,
    get_or_compute_max_fluxes,
)
from .compass import (
    CompassConfig,
    CompassResult,
    CompassScorer,
    run_compass,
)
from .fba import (
    FluxBalanceAnalyzer,
    apply_media,
    compute_yield,
    find_blocked_reactions,
    find_essential_reactions,
)
from .gene_mapping import load_gene_map, map_gene_ids
from .microclustering import (
    MicroclusterConfig,
    MicroclusterResult,
    microcluster,
    unpool_results,
)
from .preprocessing import (
    DataLoader,
    filter_cells,
    filter_genes,
    normalize_expression,
    to_dataframe,
)
from .progress import (
    ProgressCallback,
    ProgressEvent,
    RichProgress,
    null_progress,
)

__all__ = [
    # COMPASS
    "CompassConfig",
    "CompassResult",
    "CompassScorer",
    "run_compass",
    # Progress
    "ProgressCallback",
    "ProgressEvent",
    "RichProgress",
    "null_progress",
    # Gene identifiers
    "load_gene_map",
    "map_gene_ids",
    # FBA
    "FluxBalanceAnalyzer",
    "apply_media",
    "compute_yield",
    "find_blocked_reactions",
    "find_essential_reactions",
    # Preprocessing
    "DataLoader",
    "filter_cells",
    "filter_genes",
    "normalize_expression",
    "to_dataframe",
    # Microclustering
    "MicroclusterConfig",
    "MicroclusterResult",
    "microcluster",
    "unpool_results",
    # Cache
    "CompassCache",
    "MemoryCache",
    "get_or_compute_max_fluxes",
    # Batch correction
    "harmony_integrate",
    "combat_correct",
    "center_batches",
    "compute_integration_metrics",
    "select_hvr",
]
