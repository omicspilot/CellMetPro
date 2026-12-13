#!/usr/bin/env python
"""Realistic COMPASS benchmark on a genome-scale model (roadmap step 0.2).

A full genome-scale run takes hours per cell, so this script scores a random
sample of reactions against the *whole* model (``select_reactions``: every LP
is still genome-scale) and extrapolates to all reaction directions. It reports:

- seconds per LP for max fluxes (once per model) and for scoring (per cell)
- throughput and parallel efficiency for each ``n_processes``
- peak memory of the parent process and of one worker
- projected wall time per cell, and for 5k / 50k cells with microclustering

Usage::

    python benchmarks/benchmark_realistic.py --model mouse --reactions 120 \\
        --processes 1 2 4 8 --out benchmarks/BENCHMARK_RESULTS.md
"""

from __future__ import annotations

import argparse
import json
import logging
import platform
import random
import resource
import sys
import time
import warnings
from pathlib import Path

import cobra
import numpy as np
import pandas as pd

from cellmetpro.core.compass import (
    CompassConfig,
    CompassScorer,
    _max_direction_flux,
    resolve_solver,
)
from cellmetpro.models import load_gem

DATASET_SIZES = (5_000, 50_000)
CELLS_PER_MICROCLUSTER = 100


def peak_rss_mb(who: int) -> float:
    """Peak resident memory in MB (ru_maxrss is bytes on macOS, KB on Linux)."""
    rss = resource.getrusage(who).ru_maxrss
    return rss / 1e6 if sys.platform == "darwin" else rss / 1e3


def simulate_expression(genes: list[str], n_cells: int, seed: int) -> pd.DataFrame:
    """Sparse, overdispersed CP10k-like expression (about 40% zeros)."""
    rng = np.random.default_rng(seed)
    values = rng.gamma(0.5, 4.0, (len(genes), n_cells))
    values *= rng.random((len(genes), n_cells)) > 0.4
    return pd.DataFrame(
        values, index=genes, columns=[f"cell{i}" for i in range(n_cells)]
    )


def hours(seconds: float) -> str:
    return f"{seconds / 3600:.1f} h" if seconds >= 3600 else f"{seconds / 60:.0f} min"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--model", default="mouse", help="model name or path")
    parser.add_argument("--solver", default="auto")
    parser.add_argument("--reactions", type=int, default=120, help="sample size")
    parser.add_argument("--processes", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument(
        "--cells-per-process", type=int, default=2, help="cells per worker per run"
    )
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--out", type=Path, default=None, help="Markdown report")
    args = parser.parse_args()

    logging.basicConfig(level=logging.WARNING)
    warnings.filterwarnings("ignore")

    model = load_gem(args.model, auto_confirm=True)
    solver = resolve_solver(args.solver)
    internal = [r.id for r in model.reactions if not r.boundary]
    sample = random.Random(args.seed).sample(
        internal, min(args.reactions, len(internal))
    )
    genes = [g.id for g in model.genes]

    # All directions of the full model (what a real run scores)
    probe = CompassScorer(
        model,
        simulate_expression(genes, 1, args.seed),
        CompassConfig(solver=solver, show_progress=False),
    )
    n_directions_full = len(probe._reaction_directions())

    # Max fluxes: once per model, cell-independent
    config = CompassConfig(solver=solver, show_progress=False, select_reactions=sample)
    probe = CompassScorer(model, simulate_expression(genes, 1, args.seed), config)
    directions = probe._reaction_directions()
    start = time.perf_counter()
    max_fluxes = {d.score_id: _max_direction_flux(probe.model, d) for d in directions}
    t_max = (time.perf_counter() - start) / len(directions)
    n_live = sum(v > 0 for v in max_fluxes.values())

    # Each parallel batch rebuilds the model in its worker. Benchmark batches
    # hold one cell, real ones hold many cells of ~1 h each, so this cost is
    # measured and removed from the projections.
    start = time.perf_counter()
    rebuilt = cobra.io.from_json(cobra.io.to_json(probe.model))
    rebuilt.solver = solver
    t_rebuild = time.perf_counter() - start

    rows = []
    for n_proc in args.processes:
        n_cells = n_proc * args.cells_per_process
        scorer = CompassScorer(
            model,
            simulate_expression(genes, n_cells, args.seed + n_proc),
            CompassConfig(
                solver=solver,
                show_progress=False,
                select_reactions=sample,
                n_processes=n_proc,
            ),
        )
        scorer._max_flux_cache.update(max_fluxes)  # time scoring only
        penalties = scorer.compute_reaction_penalties()
        start = time.perf_counter()
        scorer.optimize_reactions(penalties)
        wall = time.perf_counter() - start
        lps = n_cells * n_live
        # parallel runs use one-cell batches here: one rebuild per cell per worker
        overhead = t_rebuild * args.cells_per_process if n_proc > 1 else 0.0
        solve_wall = max(wall - overhead, 1e-9)
        rows.append(
            {
                "n_processes": n_proc,
                "n_cells": n_cells,
                "wall_s": wall,
                "raw_lp_per_s": lps / wall,
                "lp_per_s": lps / solve_wall,
                "s_per_lp_per_core": solve_wall * n_proc / lps,
            }
        )
        print(
            f"n_processes={n_proc}: {wall:.0f} s ({solve_wall:.0f} s solving), "
            f"{lps / solve_wall:.2f} LP/s",
            flush=True,
        )

    base = rows[0]["lp_per_s"] / rows[0]["n_processes"]
    for row in rows:
        row["efficiency"] = row["lp_per_s"] / (base * row["n_processes"])
        row["raw_efficiency"] = row["raw_lp_per_s"] / (base * row["n_processes"])

    live_fraction = n_live / len(directions)
    lps_per_cell = n_directions_full * live_fraction
    report = {
        "model": args.model,
        "solver": solver,
        "machine": f"{platform.platform()} · {platform.processor() or platform.machine()}",
        "n_directions_full": n_directions_full,
        "sampled_directions": len(directions),
        "live_fraction": live_fraction,
        "s_per_max_flux_lp": t_max,
        "max_flux_total_s": t_max * n_directions_full,
        "worker_model_rebuild_s": t_rebuild,
        "rows": rows,
        "peak_rss_parent_mb": peak_rss_mb(resource.RUSAGE_SELF),
        "peak_rss_worker_mb": peak_rss_mb(resource.RUSAGE_CHILDREN),
    }
    print(json.dumps(report, indent=2))

    if args.out:
        lines = [
            f"# COMPASS benchmark: {args.model}, solver {solver}",
            "",
            f"- Machine: {report['machine']}",
            f"- Directions in the model: {n_directions_full}; sampled "
            f"{len(directions)} ({live_fraction:.0%} unblocked, blocked ones cost "
            f"no scoring LP)",
            f"- Max-flux LPs (once per model): {t_max:.2f} s each → "
            f"{hours(report['max_flux_total_s'])} total",
            f"- Peak memory: parent {report['peak_rss_parent_mb']:.0f} MB, "
            f"largest worker {report['peak_rss_worker_mb']:.0f} MB "
            f"(total ≈ parent + n_processes × worker)",
            f"- Model rebuild per parallel batch: {t_rebuild:.0f} s (removed "
            f"below; negligible for real batches)",
            "",
            "| n_processes | LP/s | s/LP/core | efficiency (raw) | 1 cell | "
            + " | ".join(
                f"{n // 1000}k cells ({n // CELLS_PER_MICROCLUSTER} microclusters)"
                for n in DATASET_SIZES
            )
            + " |",
            "|---|---|---|---|---|" + "---|" * len(DATASET_SIZES),
        ]
        for row in rows:
            per_unit = lps_per_cell / row["lp_per_s"]
            per_cell = per_unit * row["n_processes"]  # one cell runs on one core
            projections = " | ".join(
                hours(per_unit * n / CELLS_PER_MICROCLUSTER) for n in DATASET_SIZES
            )
            lines.append(
                f"| {row['n_processes']} | {row['lp_per_s']:.2f} | "
                f"{row['s_per_lp_per_core']:.2f} | {row['efficiency']:.0%} "
                f"({row['raw_efficiency']:.0%}) | "
                f"{hours(per_cell)} | {projections} |"
            )
        lines += [
            "",
            "Projections: unblocked directions × cells (or microclusters) / LP "
            "throughput; max-flux time not included (paid once per model).",
        ]
        args.out.write_text("\n".join(lines) + "\n")
        print(f"Report written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
