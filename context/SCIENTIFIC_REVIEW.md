# CellMetPro — Scientific Review

**Date:** 2026-10-21 · **Branch:** dev (`5c2b930`) · **Scope:** all science-bearing modules (COMPASS core, GPR, preprocessing, microclustering, batch correction, FBA/perturbation, differential stats, pathway/GO, trajectory, clustering); visualization/CLI/IO skimmed for interpretation issues. No code was modified.

**Bottom line:** the architecture is sound and most of the statistics and GPR logic are correct, but the COMPASS scores themselves are not yet "rock-solid". Several deviations from the original algorithm change the numbers, and one likely makes the default human model run on almost no genes. Either fix the 🔴 items before presenting or frame the method as "COMPASS-inspired" rather than "COMPASS".

> **Verification pass — 2026-12-10** (still `5c2b930`, no code changes since). Every 🔴 item and #10–#13 was re-checked against the code; #14–#17 and the 🟡 section were not re-checked line by line. Open items were resolved against the original YosefLab/Compass source (`compass/compass/penalties.py`, `compass/compass/algorithm.py`, `compass/models/MetabolicModel.py`). Corrections are marked **[Verified 2026-12-10]** inline; new findings are in "🔴 Added in verification pass" below.

> **Status — 2026-12-10:** all fixes below are committed on `dev` (`a79da6f`..`26d79e7`, not pushed). Line numbers in the findings refer to the *old* code at `5c2b930`. To review the fixes, follow [REVIEW_GUIDE.md](REVIEW_GUIDE.md).

## Fix log (committed on `dev`, `a79da6f`..`26d79e7`)

| Date | Items | Change |
|---|---|---|
| 2026-12-10 | **NEW 0** | **The penalty-minimisation LP never ran.** `model.objective = {optlang.Variable: coef}` raised inside cobra; the `except` returned the raw penalty, so every score ever produced was the penalty matrix. Fixed with an optlang objective; numerical tests vs hand-computed LP optima in `tests/test_compass_algorithm.py`. |
| 2026-12-10 | #2 #4 #5 #6 #8 #9 #9b | `core/compass.py` rewritten after the reference: penalty `1/(1+log2(1+E))` (absolute); no-GPR / missing-AND-gene → penalty 1 and included in the objective (exchanges too); non-GPR reactions scored; reactions scored per direction (`<id>`, `<id>_neg`) via forward/reverse variables, max flux per direction (fixes `abs()` bug); blocked/failed → NaN; `exchange_limit` and `solver` applied; uptake/secretion use the same LP; one shared `_score_cell` for sequential and parallel (worker rebuilds the model once per batch, not per cell); gene match-rate warning (<50%); input validation (negative → error, log-looking → warning). |
| 2026-12-10 | #3 | CLI: `--normalize` no longer log-transforms; Seurat `data` slot → `expm1`; `scale.data` refused. |
| 2026-12-10 | #7 #9a | Scores reindexed to input cell order; `unpool_results` maps by cluster name; uptake/secretion unpooled; `store_compass_result` raises instead of writing all-NaN obsm. |
| 2026-12-10 | #13 | `analysis/_multitest.adjust_pvalues` (NaN-aware) replaces all `multipletests` calls; scipy tests use `nan_policy="omit"`; Cohen's d / post-hoc drop NaN. |
| 2026-12-10 | downstream | Pathway subsystem mapping includes `<id>_neg` for reversible reactions; GO lookup strips `_neg`; pathway aggregation NaN-aware; h5ad `uns` stores penalty reaction names and `exchange_limit`. |

| 2026-12-10 | #10 #11 | `compute_reaction_consistencies` (COMPASS `-log(s+1)`, drop constant, shift min); `log2fc` flipped to group1/group2 (Seurat convention, = Cohen's d sign); `compare_groups` returns `cohens_d`; CLI `differential` tests consistencies by default (`--no-consistency`), volcano on Cohen's d, logs group orientation. |
| 2026-12-10 | #12 | `collapse_microclusters` + `count_duplicate_cells`; `run --microcluster` writes `microclusters.csv`; `differential --microclusters`; warning when most cells are duplicates. Donor-level pseudobulk in the CLI still not wired. |
| 2026-12-10 | #14 | Welch t-test; global FDR in `all_pairwise_comparisons`; pseudobulk warns on rank tests with < 4 samples/group and on `sum`. |
| 2026-12-10 | #15 #16 #17 | Trajectory BH via `adjust_pvalues`; GO terms with a = 0 count towards FDR; `min_genes` documented as reactions; `direction` filter for enrichment. GO DAG propagation and GAF symbol ↔ model ID mapping **not done**. |
| 2026-12-10 | #1 | Gene matching via model gene `id` / `name` / annotation (`gene_id_source`, auto-selects best); match-rate warning. **No orthology mapping** (human data on mouse model still not handled). |
| 2026-12-10 | 🟡 | ComBat → `scanpy.pp.combat` with covariates (worked around scanpy's singular design for categorical covariates); NaN-safe batch correction & metrics; Harmony caveat documented; DPT → `scanpy.tl.dpt`; auto-root warns; `trajectory --pseudotime` (avoid circularity); real Louvain with resolution; noise reassignment warns; marker direction option; GPR-aware perturbation scaling, NaN on failed solves; microclustering PCA on log2(x+1), Leiden fallback uses target size; cache key includes bounds. |

| 2026-12-10 (round 2) | #12 | CLI `differential --sample-col <col>` → `PseudoBulkAnalysis` (pairwise: ttest default; multi-group: anova/kruskal); donor spanning groups → exit 1; pseudobulk results now include `cohens_d`. |
| 2026-12-10 (round 2) | #1 | `core/gene_mapping.py`: `load_gene_map` / `map_gene_ids` (many-to-one summed, one-to-many copied, unmapped dropped, mapped-rate warning) + CLI `run --gene-map`. `CompassScorer` warns when > 80% of matches differ only in case (species mismatch signature). **No ortholog table shipped** → D4. |
| 2026-12-10 (round 2) | #1 real models | Checked on downloaded models: **Human-GEM** 2870/2870 genes match symbols (via `name`) and Ensembl (via `id`); **Recon3D (BiGG)** 2229/2248 via `name` or `ncbigene`; **Recon2.2 (BioModels)** gene IDs are `HGNC:nnn` with no symbols → 0% on symbol data, needs `--gene-map`. |
| 2026-12-10 (round 2) | NEW | **Recon3D transcripts double-counted:** 521 reactions have OR rules over several transcripts of one gene (`26_AT1 or 26_AT2`); with OR = sum the gene was counted 2-3x. OR now counts each expression row once. |
| 2026-12-10 (round 2) | NEW | **Model URLs dead:** VMH `Recon3D.mat` and `Recon2.v04.mat` return an HTML page, which `load_gem` cached as the model. `recon3d` → BiGG `Recon3D.json`; downloads starting with HTML are rejected and deleted. `recon2` URL still dead → D7. |
| 2026-12-10 (round 2) | #16 | `load_go_obo` / `GODag` (is_a + part_of, alt_id, obsolete skipped); `GOEnrichmentAnalyzer(go_dag=...)` propagates annotations to ancestors and fills names/namespaces; namespace filter uses term namespaces (ancestors included); GAF genes matched to model genes via `id` / `name` / annotation (`gene_id_source`, auto) with match-rate warning; GAF `NOT` qualifiers excluded (were counted as positive); `db_object_id` kept. CLI `pathway --go-obo` (warns without it). |
| 2026-12-10 (round 2) | #17 | **Regression from round 1 fixed:** `<id>` and `<id>_neg` were two units in ORA (inflated term sizes). Directions are folded into one reaction in all three ORA entry points. Docstrings state that Fisher assumes independent reactions → p-values anti-conservative, rank only. Proper fix → D8. |

**Performance note:** with real LPs, glpk takes ~2.2 s per LP on Mouse-GEM (15,641 directions) → ~9 h/cell. Microclustering is mandatory in practice; a faster solver (HiGHS via `highspy`, CPLEX/Gurobi) is the next lever. Not installed/tested.

### Decisions pending (Oumar)

| # | Decision | Options / notes | Blocking |
|---|---|---|---|
| D1 | ~~LP solver~~ **Done 2026-12-10 (HiGHS default, auto-fallback to GLPK, user can choose)** | **Benchmarked 2026-12-10** (Mouse-GEM, 15,641 directions, 1 core, same random cell): glpk 2.1–2.8 s/LP (primal ≈ dual) → ≈ 10 h/cell; HiGHS via optlang `hybrid` (highspy 1.16 + osqp) simplex 0.28–0.30 s/LP → ≈ 1.2 h/cell, interior point 0.75 s/LP; scores identical (max rel diff 9e-16). CPLEX/Gurobi free editions are size-capped (≈1000–2000 vars) → unusable for GEMs without an academic licence and not bundleable. **Recommendation:** HiGHS as default (`solver="auto"`: hybrid → glpk fallback), highspy+osqp as core deps (wheels + conda-forge on all OSes); CPLEX/Gurobi opt-in. Remaining gap (≈ 1 h/cell/core) → algorithmic levers (D9). | Real-data runs |
| D9 | **Reduce LP count** (partly done: optional `select_subsystems` / `select_reactions`, CLI `--subsystems` / `--reactions-file`; default still all reactions) | Even with HiGHS, ≈ 1.2 h per cell/microcluster per core. Options: restrict to selected subsystems (reference `--select-subsystems`), reference COMPASS "turbo" mode (score a subset of reactions, impute the rest by matrix completion), fewer microclusters. Scientific trade-off. | Interactive use in the app |
| D2 | **Reference benchmark** | Install YosefLab COMPASS (needs CPLEX academic licence) and compare on a small public subset (Th17, Wagner 2021) — or compare against published COMPASS outputs without running it. | Claiming "COMPASS" in a talk/paper |
| D3 | ~~Commits~~ | **Done 2026-12-10**: a79da6f..d7cbb46 on `dev` (5 commits, not pushed). | — |
| D4 | **Ortholog source** | Code accepts a user ortholog table (see Fix log). Decide whether to ship a default (Ensembl BioMart / HCOP 1:1 human↔mouse) in the package data, and its licence/update policy. | Human data on Mouse-GEM and vice versa |
| D5 | **"Metabolic velocity" naming** | Rename (breaking API: function/CLI names) to e.g. "score derivative along pseudotime", or keep and add a disclaimer. | Talk framing only |
| D7 | **Recon2 source** | VMH link dead. Options: BioModels Recon2.2 (`MODEL1603150001`, HGNC-ID genes → needs HGNC→symbol map), BiGG RECON1, or drop `recon2` from `MODEL_URLS`. | `load_gem("recon2")` fails (now with a clear message) |
| D8 | **Pathway test for dependent reactions** | Replace/complement Fisher ORA with a self-contained test that keeps reaction correlation: e.g. permute cell/sample labels and recompute pathway mean consistency (or camera-style variance inflation). Methodological choice + compute cost. | Calibrated pathway p-values |
| D6 | **Version bump** | Changes are breaking (scores change scale/meaning, new `_neg` rows, log2fc sign). Suggest 0.3.0 with a "results before 0.3.0 are invalid" note. | Release |

**Still open:** benchmark vs reference COMPASS output (D2, most important); faster LP solver (D1); ortholog table to ship (D4); Recon2 source (D7); calibrated pathway test (D8); "metabolic velocity" naming (D5); version bump (D6). Done in round 2: donor pseudobulk CLI, gene-map plumbing, GO DAG + ID mapping, direction collapse in ORA, real-model match rates.

---

## 🔴 Blockers (change the results)

### 1. Gene ID mismatch — likely the biggest issue
- Location: [compass.py:338-391](../cellmetpro/core/compass.py#L338-L391), [compass.py:244-246](../cellmetpro/core/compass.py#L244-L246), [compass.py:484-489](../cellmetpro/core/compass.py#L484-L489)
- Human-GEM / Mouse-GEM use **Ensembl IDs** (ENSG…, ENSMUSG…); Recon2/Recon3D use **Entrez** IDs. scRNA-seq data normally uses **gene symbols**. There is no ID-mapping layer anywhere in the package.
- Missing genes are silently treated as **zero expression** (only a log warning). With AND = min, a single missing subunit sets the whole reaction to max penalty.
- Uppercasing names to match mouse ↔ human is not orthology mapping.
- **Action:** add a mapping step (symbol ↔ Ensembl/Entrez, mouse ↔ human orthologs) and report the gene match rate; fail loudly if it is low. Check the match rate on real data first — if it is ~0%, all scores are artifacts.
- **[Verified 2026-12-10] Partly confirmed, scope narrowed.** The locally cached Mouse-GEM (`cellmetpro/models/gems/cache/mouse.xml`) uses **MGI symbols** as gene IDs (`A4galt`, `Aaas`, …; 2846 genes), so mouse data with symbols *does* match. Human-GEM (Ensembl) and Recon3D (Entrez) have not been checked locally and remain at risk. New angle: because everything is uppercased, a **human** dataset run against Mouse-GEM silently matches many genes (`TP53` ↔ `TRP53`) with no orthology check. Original COMPASS does exact-string matching plus alt symbols, with no case normalisation.

### 2. Penalty formula differs from COMPASS
- Location: [compass.py:586-598](../cellmetpro/core/compass.py#L586-L598)
- Current: `log1p(expr)` → divide by per-reaction max across cells → `1 − x`.
- Original COMPASS (to verify against the source): roughly `1 / (1 + expr)` on linear-scale normalized expression.
- Consequences: penalties are dataset-relative (adding/removing cells changes every cell's scores); every reaction has some cell with penalty ≈ 0; reactions are not comparable on an absolute scale.
- **[Verified 2026-12-10] Confirmed.** The original formula (`eval_reaction_penalties_shared`) is `(1-λ)/(1+E) + λ/(1+E_neigh)` with `E = log2(GPR(expr) + 1)`. That is, `1/(1 + log2(1+x))` per cell, absolute, with no per-reaction max across cells. Smoothing uses PCA (20 components) on `log2(expr+1)`, then kNN or Gaussian weights.

### 3. Double log transform
- CLI `--normalize` applies `log1p` ([preprocessing.py:490-492](../cellmetpro/core/preprocessing.py#L490-L492)); the Seurat default slot `data` is already log-normalized ([cli.py](../cellmetpro/cli.py) `--slot` default). COMPASS then applies `log1p` again.
- `--slot scale.data` feeds negative z-scores → log of values < −1 gives NaN → replaced by 0.
- **Action:** COMPASS should receive linear-scale normalized expression (e.g. CP10k without log); validate input scale.

### 4. Reactions without GPR are free and unscored
- Location: [compass.py:838-842](../cellmetpro/core/compass.py#L838-L842), [compass.py:980-986](../cellmetpro/core/compass.py#L980-L986)
- Transporters, spontaneous reactions and exchanges are absent from the objective → the LP can route flux through them at zero cost, deflating all scores. They are also never scored.
- **Action:** verify how original COMPASS penalizes non-GPR reactions and replicate.
- **[Verified 2026-12-10] Confirmed, and worse than stated.** In the original, `getReactionExpression` returns NaN for reactions with no gene association; `penalties.py` then sets NaN to 0, so the penalty is `1/(1+0)` = **1, the maximum**. Non-GPR reactions are in the objective at maximum cost, and exchanges are not excluded either. CellMetPro does the opposite and makes them free. The same logic covers missing genes: AND = `min` propagates NaN (one missing subunit → penalty 1), while OR = `sum_wo_nan` ignores missing isozymes.

### 5. Reversible reactions: only the forward direction is scored
- Location: [compass.py:1006-1009](../cellmetpro/core/compass.py#L1006-L1009)
- COMPASS splits reversible reactions into `_pos` / `_neg` and scores both. [`prepare_model_for_compass`](../cellmetpro/models/__init__.py#L228) performs this split but is **never called** in the pipeline.
- **[Verified 2026-12-10] Confirmed.** In the original, `make_unidirectional` keeps forward-only reactions as `_pos`, splits the others into `_pos` and an inverted `_neg`, and adds a copy only if it can carry flux. While one direction is scored, its partner's bound is closed. Additional defect: `_precompute_max_fluxes` stores `abs(objective_value)` of a **maximisation** ([compass.py:929](../cellmetpro/core/compass.py#L929); same pattern at L1068 and L1399). For a reaction forced backward (`ub < 0`) this is the magnitude of the *least* negative flux, not the maximum reverse flux.

### 6. Fallback values are on a different scale
- Location: [compass.py:997-999](../cellmetpro/core/compass.py#L997-L999), [compass.py:1019](../cellmetpro/core/compass.py#L1019), [compass.py:1186](../cellmetpro/core/compass.py#L1186), [compass.py:1404](../cellmetpro/core/compass.py#L1404)
- Blocked / infeasible / errored reactions get the raw penalty (∈ [0, 1]) instead of an LP objective value (Σ penalty·|flux|). A failed parallel batch gets 1.0 for every reaction.
- **Action:** return NaN so these do not contaminate downstream statistics.
- **[Verified 2026-12-10] Confirmed.** Note that the original COMPASS sets blocked reactions (max flux = 0) to **0** and skips the penalty solve. It never checks LP status, so it has no failure value. Choose a convention (0 for blocked, NaN for failed solves) and document it. **Must land together with #13**: NaN scores make the p-values NaN, which makes every adjusted value NaN.

### 7. Bug: microclustering + parallel → cells can receive the wrong cluster's scores
- In parallel mode, score columns are inserted in batch completion order ([compass.py:1177-1181](../cellmetpro/core/compass.py#L1177-L1181)).
- [`unpool_results`](../cellmetpro/core/microclustering.py#L230) maps clusters to columns **by position**, not by the `cluster_i` name.
- **Action:** look up by name (`f"cluster_{idx}"`); add a test with `n_processes > 1`.
- **[Verified 2026-12-10] Confirmed.** `optimize_reactions` builds `pd.DataFrame(scores)` from a dict filled in `as_completed` order and never reindexes to `self.cell_names`. Without microclustering this is harmless for h5ad, because [io.py:85](../cellmetpro/io.py#L85) realigns by name, but CSV/parquet column order changes from run to run. Fix both sides: reindex in `optimize_reactions` *and* look up by name in `unpool_results`.

### 8. Unused config / no medium
- `exchange_limit` and `solver` in `CompassConfig` are never used ([compass.py:89](../cellmetpro/core/compass.py#L89), [compass.py:95](../cellmetpro/core/compass.py#L95)).
- Max fluxes depend on whatever bounds the downloaded model ships with; COMPASS defines a medium.
- **[Verified 2026-12-10] Confirmed.** The original uses `limitExchangeReactions(limit)` and `load_media(<name>.json)`, which sets upper bounds only. `solver` is also written into `adata.uns["compass"]["config"]` ([io.py:101](../cellmetpro/io.py#L101)) as provenance, which is misleading because it is never used.

### 9. Uptake / secretion scores are not COMPASS
- Location: [compass.py:1247-1354](../cellmetpro/core/compass.py#L1247-L1354)
- Heuristic: scale internal bounds by `1 − penalty`, then max/min exchange flux. This measures flux capacity, not a COMPASS penalty score. Metabolite-ID collisions (exchange vs demand for the same metabolite) silently overwrite each other.
- **[Verified 2026-12-10]** Original `compass_exchange` adds `_UPTAKE`/`_SECRETION` variables, constrains each to `BETA × max`, and scores the penalty-minimisation objective, the same LP as reactions. Not re-checked line by line here.

---

## 🔴 Added in verification pass (2026-12-10)

### 9a. Microclustering + `--compute-exchange`: uptake/secretion never unpooled
- Location: [cli.py:665-672](../cellmetpro/cli.py#L665-L672), [io.py:105-111](../cellmetpro/io.py#L105-L111)
- Only `reaction_penalties` and `reaction_scores` go through `unpool_results`. Uptake and secretion keep `cluster_i` columns.
- CSV/parquet: written at cluster level with no indication. h5ad: `reindex(columns=adata.obs_names)` matches no columns → `X_compass_uptake` / `X_compass_secretion` are **silently all-NaN**.
- **Action:** unpool all four result frames; assert cell-name overlap in `store_compass_result` for every frame, not only scores.

### 9b. Max-flux sign error for reverse-only reactions
- See the #5 note: `abs()` of a maximisation at [compass.py:929](../cellmetpro/core/compass.py#L929), L1068 and L1399. Goes away once reactions are split into `_pos`/`_neg`.

---

## 🟠 Statistics & interpretation

### 10. Inverted interpretation
- Scores are penalties (**higher = less active**), yet log2FC is computed directly on them and the volcano plot labels positive values "Up-regulated" ([differential.py:96](../cellmetpro/analysis/differential.py#L96), [volcano.py:123](../cellmetpro/visualization/volcano.py#L123)).
- COMPASS paper convention: transform `−log(score)`, subtract the minimum, report **Cohen's d + Wilcoxon**.
- log2 ratios of LP objectives are not meaningful and become NaN once values can be negative (e.g. after batch correction).

### 11. Inconsistent sign conventions
- log2FC = group2 / group1, but Cohen's d = group1 − group2 (same module).
- CLI auto-picks group order alphabetically ([cli.py](../cellmetpro/cli.py) `sorted(unique_groups)`).

### 12. Pseudoreplication
- Cell-level tests treat cells as independent → p-values become astronomically small with thousands of cells.
- **After microclustering it is much worse:** all cells in a microcluster share identical scores, so each microcluster is counted ~100×.
- **Action:** test at microcluster or donor level; make `PseudoBulkAnalysis` the default when donor info exists.

### 13. NaN p-values passed to `multipletests`
- Constant reactions (e.g. blocked ones) give NaN p-values; with statsmodels this very likely turns **all** BH-adjusted values into NaN. Verify with a one-liner; drop NaNs before correction.
- **[Verified 2026-12-10] Confirmed.** On statsmodels 0.14.6, `multipletests([0.01, 0.02, nan, 0.5], method="fdr_bh")` returns `[nan, nan, nan, nan]`. Which tests produce NaN on constant input (scipy 1.16.3): `ranksums` (the default `"wilcoxon"`) gives 1.0, `mannwhitneyu` gives 1.0, `ttest_ind` gives **NaN**. So today it triggers with `method="ttest"` or with NaN scores, which #6's fix would introduce. Affects all `multipletests` calls in `differential.py` (L122, L363, L871, L962) and `pathway.py` (L197, L430, L636).

### 14. Minor test choices
- `ttest_ind` uses equal variances → prefer Welch (`equal_var=False`).
- Pseudobulk accepts 2 replicates per group: Mann-Whitney 2-vs-2 has a minimum p ≈ 0.33; `ranksums` normal approximation is invalid at that size.
- Pseudobulk `sum` aggregation is meaningless for scores (depends on cell counts).
- `all_pairwise_comparisons` applies FDR per pair, not globally.

### 15. Trajectory "padj" is not a correct BH
- Location: [trajectory.py:558-560](../cellmetpro/analysis/trajectory.py#L558-L560) — `p * n / rank` without the cumulative-minimum step. Use `multipletests(..., method="fdr_bh")`.

### 16. GO enrichment
- Terms with `a == 0` are skipped **before** FDR → under-correction ([pathway.py:392](../cellmetpro/analysis/pathway.py#L392)).
- No propagation along the GO DAG (true-path rule); GAF annotations are direct only.
- GAF column 3 (symbols) vs model Ensembl IDs → same mismatch as #1.
- `min_genes` actually counts reactions.

### 17. Enrichment assumptions
- Fisher/ORA assumes reaction independence; GEM reactions are highly dependent (shared GPRs, coupled fluxes) → anti-conservative p-values.
- Up- and down-regulated reactions are pooled (direction ignored).

---

## 🟡 Naming / approximations to be careful about in a talk

- **"ComBat" is not ComBat** ([batch_correction.py:147-262](../cellmetpro/core/batch_correction.py#L147-L262)): fixed 0.5 shrinkage instead of empirical Bayes; the `covariates` argument is ignored (removes biology when batch is confounded with condition); "non-parametric" mode is per-batch z-scoring. Use `scanpy.pp.combat` / pyComBat.
- **Harmony → inverse PCA back to reaction space** ([batch_correction.py:138-141](../cellmetpro/core/batch_correction.py#L138-L141)): non-standard; DE on reconstructed values is questionable. Prefer batch as a covariate in the model.
- **Trajectory:** "dpt" is not Haghverdi's DPT (unweighted Euclidean distance on diffusion components, no eigenvalue weighting / right-eigenvector conversion); "principal_curve" is just PC1 ordering; default root = `argmin(PC1)` and PC sign is arbitrary → direction of pseudotime is arbitrary. **Circularity:** pseudotime is computed from the same scores that are then tested against it (double dipping) — pseudotime should come from the transcriptome (scanpy/Monocle) and be passed in.
- **Clustering:** "louvain" actually runs leidenalg with ModularityVertexPartition and ignores `resolution`; DBSCAN/HDBSCAN noise is force-assigned to clusters (hides outliers); `get_cluster_markers` ranks by lowest penalty — convention undocumented.
- **Perturbation:** bound scaling ignores GPR logic (knocking down one isozyme in an OR rule should not reduce flux); scaling ±1000 bounds usually has no effect; failed solves return all-zero fluxes indistinguishable from real results; single FBA solutions are non-unique → compare with pFBA/FVA instead.
- **Microclustering:** PCA on whatever scale the input has (unscaled); pooling by mean of log values if input is logged; Leiden fallback ignores `cells_per_cluster` (hard-coded `// 100`).
- **Penalty smoothing:** KNN on full raw expression with cosine distance (COMPASS-like but typically done in PCA space) — minor.
- "Metabolic velocity" may be confused with RNA velocity; branch-point detection is a home-made heuristic.
- IO: penalties stored in `obsm` have a different reaction set/order than scores but no reaction names of their own ([io.py](../cellmetpro/io.py)).
- Cache hash uses only model id + counts, ignores bounds/medium ([cache.py:89](../cellmetpro/core/cache.py#L89)) — not used by the pipeline, low impact.
- `ParsedGPR.genes` is not deduplicated despite the comment — harmless.

---

## ✅ What is correct

- GPR: AND = min / OR = sum (COMPASS defaults); parser respects precedence and parentheses.
- LP skeleton: maximize reaction → constrain to β·max (β = 0.95) → minimize Σ penalty·(forward + reverse) — matches the COMPASS concept.
- Dunn (with tie correction), Conover-Iman, Cohen's d with pooled SD, Kruskal-Wallis / ANOVA, Tukey HSD, one-sided Fisher ORA, pseudobulk design — correctly implemented.
- CP10k + `log1p` normalization (standard); cobra-based gene knockouts and essentiality respect GPRs.

---

## Priority before presenting

1. Gene-ID mapping + match-rate report (#1).
2. **Benchmark against the original COMPASS** on a small public dataset (e.g. a Th17 subset from Wagner et al. 2021). There is currently no validation against reference output ([benchmarks/benchmark_compass.py](../benchmarks/benchmark_compass.py) only times synthetic runs) — a scientific team will ask.
3. Fix #2–#7 and the sign/direction conventions (#10–#11).
4. Then statistics hygiene: #12, #13, #15, #16.

> **[Updated 2026-12-10]** Suggested order after verification: (a) #2 + #3 + #4 + #5 as one change, since they all alter the numbers; (b) #6 + #13 together; (c) #7 + #9a with `n_processes > 1` and `--microcluster --compute-exchange` tests; (d) gene-ID mapping for human models (#1); (e) benchmark against reference COMPASS; (f) the remaining statistics items.

## Open items to verify
- ~~Exact COMPASS penalty formula and handling of non-GPR reactions~~ → **resolved 2026-12-10**, see #2 and #4.
- ~~statsmodels `multipletests` behaviour with NaN p-values~~ → **resolved 2026-12-10**: all NaN, see #13.
- Gene match rate: Mouse-GEM uses MGI symbols (matches symbol data). **Human-GEM and Recon3D are still unchecked**: only `mouse.xml` is cached locally.
- How original COMPASS maps mouse genes (orthologs vs alt symbols): `MetabolicModel.py` does no species conversion, so it happens elsewhere (likely in model loading or species handling).
