# Review guide — scientific-correctness changes (2026-12-10)

A walkthrough for reviewing, by hand, the changes made with Claude on 2026-12-10.
The findings and the reasons behind each fix are in [SCIENTIFIC_REVIEW.md](SCIENTIFIC_REVIEW.md)
(numbered items #1–#17, plus "NEW" findings in the Fix log). Open decisions are its
"Decisions pending" table (D1–D9).

- **Range:** `5c2b930..26d79e7` on `dev`. 6 commits, 31 files, about +3700 / −1550 lines. Not pushed.
- **State at handover:** black, ruff and mypy clean; pytest 754 passed, 2 skipped.
- **Reference implementation** used for every COMPASS decision: YosefLab/Compass,
  `compass/compass/penalties.py`, `compass/compass/algorithm.py`,
  `compass/models/MetabolicModel.py`.

Tick boxes as you go. Under "Check", the questions are the ones that matter scientifically.
Style is secondary.

---

## How to read it

```bash
git log --oneline 5c2b930..26d79e7         # the 6 commits
git show --stat <sha>                      # files of one commit
git diff 5c2b930 26d79e7 -- <file>         # whole change of one file
git difftool 5c2b930 26d79e7 -- <file>     # side by side, if configured
pytest tests/test_compass_algorithm.py -v  # the numerical tests, read alongside the code
```

`core/compass.py` was rewritten (about 1800 changed lines), so its diff is not readable. Read the
**new file top to bottom** instead, with the reference `algorithm.py` / `penalties.py` open next to it.

Suggested order: commit 1 → 6 below. Commits 1 and 2 change the numbers; the rest is plumbing.

---

## 1. `a79da6f` fix(compass): align COMPASS core with the reference algorithm

Files: `core/compass.py`, `core/microclustering.py`, `core/cache.py`, `core/gene_mapping.py` (new),
`core/__init__.py`, `models/__init__.py`, `io.py`, tests `test_compass_algorithm.py` (new),
`test_core.py`, `test_gene_mapping.py` (new), `test_io.py`.

### `core/compass.py`: read in this order
- [ ] **Constants and `CompassConfig`**: `BETA=0.95`, `EXCHANGE_LIMIT`, `REVERSE_SUFFIX="_neg"`,
  `BLOCKED_TOL`. `__post_init__` validation. `cache_max_fluxes` and `precompute_gpr` are
  deprecated no-ops.
  *Check:* do the defaults match the reference (β = 0.95, exchange limit, λ = 0)?
- [ ] **GPR (`ParsedGPR`, `AND_FUNCTIONS` / `OR_FUNCTIONS`)**: AND = `min`, which *propagates* NaN
  (a missing subunit makes the reaction undefined, so its penalty is 1). OR = sum *ignoring* NaN.
  An OR now counts each expression row once (fixes Recon3D transcripts `26_AT1 or 26_AT2`).
  *Check:* reference `MetabolicModel.getReactionExpression`. Is NaN → penalty 1 really what it does?
- [ ] **`_build_gene_index` / `_gene_identifiers`**: match expression names against model gene
  `id`, `name` or annotation keys, case-insensitively. `auto` picks the source that matches the
  most genes. `_warn_case_only_matches` warns when more than 80% of matches differ only in case
  (human data on a mouse model).
  *Check:* is the 80% / ≥ 20 genes heuristic reasonable? Is anything matched wrongly when a symbol
  happens to equal an ID?
- [ ] **Penalties (`compute_reaction_penalties`, `_neighborhood_average`)**:
  `(1-λ)/(1+E) + λ/(1+E_neigh)` with `E = log2(GPR + 1)` and undefined E → 0 (penalty 1).
  Neighbours: PCA (20 components) on `log2(x + 1)`, kNN excluding self.
  *Check:* reference `penalties.py::eval_reaction_penalties_shared`. Is smoothing applied to
  E or to penalties in the reference?
- [ ] **Directions (`Direction`, `reaction_directions`, `_reaction_directions`)**: forward if
  `ub > 0`, reverse (`<id>_neg`) if `lb < 0`; boundary reactions are excluded from reaction scores.
  *Check:* the reference splits models into unidirectional reactions (`make_unidirectional`).
  Here forward and reverse variables are used instead. Is that equivalent? (The partner direction
  is not closed explicitly; the penalty on both variables makes a cycle through it costly.)
- [ ] **LP (`_max_direction_flux`, `_set_penalty_objective`, `_score_cell`)**: maximise the
  direction, then fix its flux to `β × max` and minimise Σ penalty × (forward + reverse) over
  **all** reactions, exchanges included. Blocked directions or failed solves → NaN.
  *Check:* this is the heart of COMPASS. Compare with reference `algorithm.py` (the
  `compass_reactions` loop). **This LP never ran before this commit**: `test_scores_match_lp_optimum`
  checks it against a hand-computed optimum.
- [ ] **Parallel (`_run_lp_parallel`, `_score_batch_worker`)**: the worker rebuilds the model once
  per batch. Results are reindexed to input order; a failed batch gives NaN.
- [ ] **Exchange scores (`_exchange_directions`, `_compute_exchange_scores`)**: same LP per
  metabolite uptake / secretion direction.
  *Check:* reference uptake/secretion handling (it adds exchange reactions per metabolite;
  here only the model's existing boundary reactions are used).
- [ ] **Input checks (`_validate_expression_scale`)**: negative values raise; a maximum ≤ 20 with
  non-integer values warns "log-transformed?".

### Other files
- [ ] `core/microclustering.py`: `unpool_results` maps clusters **by name** (bug: cells received
  another cluster's scores). PCA on `log2(x+1)`. The Leiden fallback uses the target cluster size.
- [ ] `core/gene_mapping.py`: `map_gene_ids`: many-to-one **summed** (linear scale, like OR =
  sum), one-to-many **copied**, unmapped genes dropped.
  *Check:* is copying correct for one-to-many orthologs, or should they be split?
- [ ] `core/cache.py`: the cache key includes bounds and stoichiometry.
- [ ] `models/__init__.py`: the `recon3d` URL now points to BiGG (the VMH link served HTML).
  `_check_not_html` rejects web pages instead of caching them. `recon2` is still dead (D7).
- [ ] `io.py`: uptake/secretion stored only when cells overlap (raises otherwise); `uns`
  records penalty reaction names, `exchange_limit`, `gene_id_source`.

### Tests to read
- [ ] `tests/test_compass_algorithm.py`: toy model docstring at the top. Every expected value is
  derived by hand there; verify one or two on paper.

---

## 2. `c08fa9e` fix(stats): NaN-aware FDR, consistent effect signs, GO/ORA corrections

Files: `analysis/_multitest.py` (new), `analysis/differential.py`, `analysis/pathway.py`,
`analysis/__init__.py`, tests.

- [ ] `_multitest.adjust_pvalues`: corrects only finite p-values (statsmodels returns all-NaN
  if any value is NaN). All `multipletests` calls are replaced.
- [ ] `compute_reaction_consistencies`: `-log(score + 1)`, drops constant/blocked reactions,
  shifts the minimum. **Higher = more active** from here on.
  *Check:* reference COMPASS postprocessing (the tutorial notebook). Does it shift by the minimum
  per reaction or globally?
- [ ] Sign conventions: `log2fc = log2(mean1/mean2)` and `cohens_d = group1 − group2` (positive =
  higher in group1). `_pooled_std` / `_cohens_d` helpers.
- [ ] Welch t-test; `all_pairwise_comparisons` corrects FDR globally.
- [ ] `collapse_microclusters` / `count_duplicate_cells`: one observation per microcluster
  (pseudoreplication #12). `max_impurity=0.1`: a microcluster mixing groups is assigned to its
  majority or dropped. Check which.
- [ ] `PseudoBulkAnalysis`: nan-mean, warns on `sum`, warns for rank tests with < 4 samples per
  group, returns `cohens_d` (between sample means).
- [ ] `pathway.py`:
  - [ ] `<id>_neg` mapped to its subsystem; `_collapse_directions` counts a reaction **once** in
    ORA (all three entry points).
  - [ ] `_significant_mask` + `direction` ("up" / "down" / "both").
  - [ ] GO: terms with no hit still count towards FDR, then are dropped from the output.
  - [ ] `GODag` / `load_go_obo`: `is_a` + `part_of` only, `alt_id` resolved, obsolete skipped.
    *Check:* should `regulates` propagate? (Standard tools such as goatools don't by default.)
  - [ ] `GOEnrichmentAnalyzer(go_dag=..., gene_id_source=...)`: annotations propagated to
    ancestors; model genes matched to GAF `gene_id` / `db_object_id`; match-rate warning.
  - [ ] `load_go_annotations_from_gaf`: skips `NOT` qualifiers (they were counted as positive).
  - [ ] Docstring caveat: Fisher assumes independent reactions, so p-values are optimistic (D8).

---

## 3. `0bc27a2` fix(analysis): real ComBat, DPT and Louvain; GPR-aware perturbations

- [ ] `core/batch_correction.py`: `combat_correct` → `scanpy.pp.combat` on variable rows.
  Covariates are passed as numeric drop-first dummies `cov:<col>=<level>`, because scanpy built a
  singular design from categoricals. NaN filled with the row mean, then restored.
  `parametric=False` warns (it is per-batch standardisation, not non-parametric ComBat).
  *Check:* is ComBat on consistencies (not raw scores) the intended usage? It is documented in
  the CLI messages.
- [ ] `analysis/trajectory.py`: `_compute_dpt` uses scanpy (neighbors → diffmap → `iroot` → dpt).
  BH via `adjust_pvalues`. Warns on automatic root. Docstrings note circularity: pseudotime should
  come from the transcriptome.
- [ ] `analysis/clustering.py`: "louvain" = igraph `community_multilevel(resolution=...)`, seeded.
  Noise reassignment warns. `get_cluster_markers(higher_is_active=False)`.
- [ ] `analysis/perturbation.py`: `_reaction_capacity_scale` evaluates the GPR with min/sum, so
  knocking down one isozyme doesn't block the reaction; scale 0 → `gene.knock_out()`. Failed solve
  → NaN series.

---

## 4. `3d4471d` feat(cli): linear-scale input, gene maps, microcluster and pseudobulk tests

Only `cli.py` + `tests/test_cli.py`. Go through it subcommand by subcommand:
- [ ] `run`: Seurat `scale.data` → error; `data` slot → `expm1` (sparse-safe); `--normalize`
  without log; `--gene-id-source`, `--gene-map`; writes `microclusters.csv`; unpools exchange scores.
- [ ] `differential`:
  - consistencies by default (`--no-consistency`)
  - `--microclusters`; duplicate-cell warning
  - `--sample-col` → pseudobulk branch (ttest default, multi-group anova/kruskal)
  - `_finish_differential` shared tail
  - volcano plots Cohen's d
  - *Check:* `--method` defaults to `None` and is resolved per branch (`wilcoxon` for cells,
    `ttest` for pseudobulk).
- [ ] `batch-correct --covariates`, `trajectory --pseudotime`, `pathway --go-obo`.

---

## 5. `d7cbb46` docs: changelog and README

- [ ] `CHANGELOG.md` `[Unreleased]`: is the "results before this release are invalid" message
  clear enough? (Version bump: D6.)
- [ ] `README.md`: linear-scale input, consistency workflow, background section, performance
  and gene-identifier notes.

---

## 6. `26d79e7` feat(compass): default to HiGHS solver with optional reaction selection

- [ ] `resolve_solver` (in `core/compass.py`): `auto` → `hybrid` (HiGHS) else GLPK with a
  warning. Aliases `highs` / `highspy`; unavailable → `ValueError`. The resolved name is stored as
  `scorer.solver` and in `result.config.solver`.
- [ ] `_selected_reactions`: union of `select_subsystems` (case-insensitive) and
  `select_reactions`. Unknown names warn; an empty selection raises. Only the scored set shrinks;
  the LP keeps the whole model (`test_selection_does_not_change_scores`).
- [ ] `pyproject.toml`: `highspy`, `osqp`, `optlang>=1.8` are core dependencies;
  `conda_config.yaml` likewise.
- [ ] CLI `run --solver`, `--subsystems`, `--reactions-file`; `ValueError` → exit 1.

**Benchmark behind D1** (Mouse-GEM, 15,641 directions, one core, simulated cell). To reproduce:
build a `CompassScorer` with `solver="glpk"` vs `"highs"`, take about 25 random directions from
`_reaction_directions()`, compute `_max_direction_flux`, then time `_score_cell`.

| Solver | s / scoring LP | ≈ per cell |
|---|---|---|
| GLPK (primal ≈ dual) | 2.1–2.8 | 10 h |
| HiGHS simplex | 0.28–0.30 | 1.2 h |
| HiGHS interior point | 0.75 | 3 h |

Scores were identical (relative difference ≤ 1e-15). An end-to-end parallel run (2 workers, HiGHS)
on glycolysis matched sequential GLPK exactly, 92 s vs 332 s.

---

## Not verified yet (worth doing during the review)

- [ ] **Benchmark against reference COMPASS output** (D2): the most important missing validation.
  The current tests prove the LP is solved correctly, not that it is the *same* LP as the reference.
- [ ] Real scRNA-seq dataset end to end (match rate, runtime, sanity of top reactions).
- [ ] Human data on Mouse-GEM with a real ortholog table (D4).
- [ ] Each commit builds and passes tests on its own; only the final state was tested.

## After the review

Record the outcome in the "Fix log" / "Decisions pending" tables of `SCIENTIFIC_REVIEW.md`, then
decide D2–D9. The GUI work (roadmap 0.1 → progress protocol) depends on D9 for the defaults it
shows.
