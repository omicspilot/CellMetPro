# Changelog

All notable changes to CellMetPro are documented here.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).
This project adheres to [Semantic Versioning](https://semver.org/).

---

## [Unreleased]

Scientific-correctness release. **COMPASS scores change completely**: results
produced by earlier versions should be regenerated.

### Fixed

- **The COMPASS optimization never ran.** The penalty objective was built with
  a construct cobra rejects; the error was swallowed and every reaction
  "score" was its raw penalty. Scores are now true LP optima, verified against
  hand-computed optima in `tests/test_compass_algorithm.py`.
- **Penalties follow the reference COMPASS formula** `1 / (1 + log2(1 + E))`
  on linear-scale expression; they are absolute (no per-dataset rescaling).
- **Reactions without GPR, and AND-rules with a missing gene, get penalty 1**
  and are part of the objective (they used to be free flux routes). They are
  also scored.
- **Both directions of reversible reactions are scored** (`<id>`, `<id>_neg`);
  max flux is computed per direction (fixes reverse-only reactions).
- **Blocked directions and failed solves are NaN** instead of a raw penalty
  (or 1.0 for a failed parallel batch).
- `exchange_limit` and `solver` config options are applied.
- Uptake / secretion scores use the same COMPASS LP as reactions.
- **Parallel scoring kept batch-completion order**: with microclustering,
  cells could receive another microcluster's scores. Scores are reindexed to
  the input order and `unpool_results` maps clusters by name.
- With `--microcluster --compute-exchange`, uptake/secretion scores were not
  unpooled (all-NaN in h5ad).
- **One NaN p-value made every BH-adjusted p-value NaN**; correction is now
  NaN-aware everywhere. Trajectory `padj` is a proper (monotone) BH.
- GO enrichment counted only terms with a hit towards the FDR correction.
- `all_pairwise_comparisons` corrects across all tests, not per pair.
- Clustering `louvain` ran Leiden and ignored `resolution`; now Louvain.
- `combat_correct` is real ComBat (`scanpy.pp.combat`) and protects
  `covariates`; NaN no longer zero-filled in batch correction.
- `dpt` pseudotime uses `scanpy.tl.dpt` (Haghverdi et al. 2016).
- Perturbation: partial knockdowns respect GPR logic (isozymes); failed solves
  return NaN instead of all-zero fluxes.
- Max-flux cache key includes bounds and stoichiometry.
- OR rules count each measured gene once (Recon3D lists several transcripts
  of one gene, which were summed 2-3x).
- Enrichment (subsystem / GO) counts the two directions of a reaction once.
- GAF loading skips `NOT`-qualified (negative) annotations.
- `recon3d` model URL (VMH served an HTML page) now points to BiGG; model
  downloads that return HTML are rejected instead of cached.

### Changed (breaking)

- `CompassScorer` expects **linear-scale** expression; negative input raises,
  log-looking input warns. CLI `run --normalize` no longer log-transforms;
  Seurat `data` slot is converted with `expm1`; `scale.data` is refused.
- Reaction score rows include `<id>_neg`; penalties cover every model reaction.
- **`log2fc` is now `group1 / group2`** (positive = higher in group1), matching
  Cohen's d and Seurat's convention. `compare_groups` also returns `cohens_d`.
- CLI `differential` tests consistencies `-log(score + 1)` by default
  (`--no-consistency` to opt out) and plots Cohen's d.
- t-tests are Welch's (unequal variances).
- `CompassConfig.cache_max_fluxes` / `precompute_gpr` are deprecated no-ops.
- **Default LP solver is HiGHS** (`CompassConfig.solver="auto"`: HiGHS if
  installed, else GLPK). `highspy`, `osqp` and `optlang>=1.8` are now
  dependencies. Scores are identical to GLPK; ~8x faster on genome-scale
  models (Mouse-GEM: 0.3 s vs 2.4 s per LP).

### Added

- `compute_reaction_consistencies`, `collapse_microclusters`.
- Gene identifier matching via model gene `id`, `name` or annotations
  (`CompassConfig.gene_id_source`, CLI `--gene-id-source`), with a match-rate
  warning below 50%.
- CLI: `run` writes `microclusters.csv`; `differential --microclusters`
  tests per microcluster; `batch-correct --covariates`;
  `trajectory --pseudotime` for transcriptome-derived pseudotime.
- Enrichment `direction` filter ("up" / "down" / "both").
- CLI `differential --sample-col <col>`: donor/sample-level pseudobulk
  testing (`PseudoBulkAnalysis`, which now also returns `cohens_d`).
- `map_gene_ids` / `load_gene_map` and CLI `run --gene-map` to translate
  expression gene IDs (e.g. human -> mouse orthologs); warning when gene
  matches differ from the model only in letter case (likely species mismatch).
- `run --solver {auto,highs,glpk,cplex,gurobi}`; the solver used is recorded
  in `config.json` and the result config.
- `cellmetpro app` command and `cellmetpro[app]` extra (Shiny, SQLAlchemy,
  Alembic, Pydantic): starts the graphical app in the browser (placeholder
  page for now; see `context/ROADMAP.md`).
- Progress protocol (`cellmetpro.core.progress`): `CompassScorer(...,
  progress=callback)` / `run_compass(progress=...)` receive
  `ProgressEvent(step, done, total)`; terminal bars are now one adapter
  (`RichProgress`), selected by `show_progress` as before.
- Optional reaction selection to cut run time (`CompassConfig.select_subsystems`
  / `select_reactions`, CLI `run --subsystems` / `--reactions-file`); the LP
  still uses the whole model, default remains all reactions.
- GO: `load_go_obo` / `GODag` and CLI `pathway --go-obo` propagate annotations
  to ancestor terms (true-path rule); GO annotations matched to model genes via
  `id` / `name` / annotations (`gene_id_source`), with a match-rate warning.

---

## [0.2.0] – 2026-06-17

### Added

- **Pseudo-bulk differential analysis** (`PseudoBulkAnalysis` class in
  `cellmetpro.analysis.differential`) — correct multi-sample statistics that
  avoid pseudoreplication by aggregating cell scores per biological replicate
  before testing. Supports mean and sum aggregation; pairwise comparison with
  t-test, Wilcoxon, and Mann-Whitney U; multi-group comparison with ANOVA and
  Kruskal-Wallis; enforces ≥2 replicates per group.
- **AnnData round-trip** (`cellmetpro.io`) — four store functions write all
  CellMetPro results back into the original `.h5ad` object following scanpy
  conventions: `store_compass_result`, `store_differential_result`,
  `store_pathway_result`, and `store_pseudotime`. Handles partial cell overlap
  with NaN fill, float32 storage for memory efficiency, and chainable returns.
- **CLI h5ad output** now uses `store_compass_result` to embed results into the
  input AnnData rather than creating a standalone object.

### Improved

- **Test coverage raised from 71% to 80%** — 664 tests across all modules,
  including new suites for `io.py` (28 tests), pseudo-bulk analysis (25 tests),
  perturbation edge cases, reporting internals, and visualization coverage paths.
- **Black `target-version` pinned to `["py310", "py311"]`** to ensure
  formatting is stable across all CI Python versions (3.10, 3.11, 3.12).
- **Mypy** — fixed two `Any | None` narrowing errors in `PseudoBulkAnalysis`
  via explicit `assert sample_groups is not None` guards.

---

## [0.1.0] – 2026-03-18

First public release of CellMetPro — a Python package for analyzing and
visualizing cellular metabolic profiles from single-cell RNA-seq data using
flux balance analysis (FBA).

### Core engine

- **COMPASS algorithm** — cell-level reaction penalty and score computation
  from gene expression via GPR rules and FBA
- **FBA utilities** — cobra-based solver wrappers with multi-process support
- **Microclustering** — aggregate cells into metacells before scoring to reduce
  compute cost on large datasets
- **Batch correction** — mean-centering and ComBat integration across
  experimental batches; highly variable reaction (HVR) selection
- **Data loading** — CSV, TSV, h5ad (AnnData), MTX, and Seurat RDS formats

### Analysis modules

- **Differential analysis** — pairwise Wilcoxon / t-test / Mann-Whitney U
  with BH and Bonferroni correction; Cohen's d effect sizes; multi-group
  Kruskal-Wallis / ANOVA; Dunn, Tukey, and Conover post-hoc tests;
  all-pairwise comparisons
- **Clustering** — Leiden (via igraph/leidenalg), K-means, and hierarchical
  clustering on metabolic profiles; UMAP, t-SNE, and PCA embeddings; cluster
  marker identification
- **Pathway analysis** — reaction-to-pathway mapping; enrichment scoring;
  GO term enrichment with BH correction
- **Trajectory analysis** — pseudotime ordering; dynamic reaction detection;
  metabolic velocity computation
- **Perturbation analysis** — in-silico gene/reaction knock-out and
  over-expression simulations

### Visualization

- UMAP / t-SNE / PCA embeddings with continuous and categorical coloring;
  automatic outside-legend placement for >10 categories
- Reaction and pathway heatmaps with hierarchical clustering and z-score scaling
- Violin and box plots per reaction per group
- Dot plots for reaction activity and GO enrichment
- Volcano and MA plots for differential results
- PCA variance-explained bar chart
- Feature-on-embedding grid plots
- Interactive Plotly scatter plots and feature expression panels
- Streamlit dashboard (`cellmetpro dashboard`)

### CLI

- `cellmetpro run` — end-to-end scoring pipeline
- `cellmetpro differential` — group comparison with auto barcode normalization
  (handles 10x GEM well suffixes)
- `cellmetpro cluster` — Leiden / K-means clustering with UMAP embedding
- `cellmetpro pathway` — pathway enrichment analysis
- `cellmetpro trajectory` — pseudotime and dynamic reaction analysis
- `cellmetpro batch-correct` — batch effect correction
- `cellmetpro perturbation` — in-silico perturbation
- `cellmetpro report` — HTML summary report generation
- `cellmetpro dashboard` — interactive Streamlit dashboard
- `cellmetpro sample-data` — download built-in sample datasets
- Shell auto-completion via `argcomplete`
- `--plot` flag auto-opens generated figures with the OS default viewer

### Infrastructure

- CI pipeline (GitHub Actions) — test matrix: Ubuntu + macOS × Python
  3.10 / 3.11 / 3.12; black formatting check; ruff lint
- Automated PyPI publish on GitHub Release (OIDC trusted publishing)
- Codecov coverage reporting
- 474 unit and integration tests; 71 % line coverage

[0.1.0]: https://github.com/ndiayeoumar/CellMetPro/releases/tag/v0.1.0
