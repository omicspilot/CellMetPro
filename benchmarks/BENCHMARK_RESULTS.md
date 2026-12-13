# COMPASS benchmark: mouse, solver hybrid

- Machine: macOS-27.2.1-arm64-arm-64bit-Mach-O · arm
- Directions in the model: 15641; sampled 165 (82% unblocked, blocked ones cost no scoring LP)
- Max-flux LPs (once per model): 0.32 s each → 1.4 h total
- Peak memory: parent 1268 MB, largest worker 842 MB (total ≈ parent + n_processes × worker)
- Model rebuild per parallel batch: 16 s (removed below; negligible for real batches)

| n_processes | LP/s | s/LP/core | efficiency (raw) | 1 cell | 5k cells (50 microclusters) | 50k cells (500 microclusters) |
|---|---|---|---|---|---|---|
| 1 | 3.13 | 0.32 | 100% (100%) | 1.1 h | 56.7 h | 567.3 h |
| 2 | 6.19 | 0.32 | 99% (72%) | 1.1 h | 28.7 h | 287.1 h |
| 4 | 8.58 | 0.47 | 68% (55%) | 1.7 h | 20.7 h | 207.3 h |
| 8 | 8.67 | 0.92 | 35% (31%) | 3.3 h | 20.5 h | 205.0 h |

Projections: unblocked directions × cells (or microclusters) / LP throughput; max-flux time not included (paid once per model).

## Notes (2026-12-13)

- Machine: Apple Silicon, 8 cores (4 performance + 4 efficiency), 16 GB RAM.
- A second run (sampled cells for n_processes = 1, 2, 4, 6) reproduced these rows:
  3.45, 6.13, 8.33 and 8.34 LP/s. Throughput plateaus at the number of performance
  cores; efficiency cores add nothing. The second run's 8-process step was stopped
  because the machine was busy with other work.
- Implications for app defaults (roadmap 0.2):
  - `n_processes`: physical performance cores (here 4), not `os.cpu_count()`.
  - Memory: about 1.3 GB plus 0.85 GB per worker, so about 4.7 GB at 4 workers.
  - Run time is dominated by LPs: estimate as unblocked directions (about 82% of
    15.6k on Mouse-GEM) × microclusters ÷ LP/s, plus about 1.4 h of max fluxes once.
    The UI should show this before a job starts.
  - Default microclustering (100 cells per cluster): 5k cells take about 20 h and
    50k cells about 200 h on this machine. Subsystem selection (D9) is the main lever
    for interactive use.
