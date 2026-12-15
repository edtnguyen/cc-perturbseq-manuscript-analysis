# Native PAH effect/statistics audit

**The archived native CRT coefficients are not yet valid inputs to the Gaussian finite-effect campaign:** their sampling SE/covariance is not exported, and the exact imported programDE transformation is not pinned in this repository. The adapter needs an explicit estimator, uncertainty export and compatible observation model.

This is a static audit of commit `e115c2d19eca6c96ced81ffd17b10ea1adef4b23` in `edtnguyen/cc-perturbseq-manuscript-analysis`. I read archived notebook mirrors and embedded text outputs, without executing notebooks or accessing current Sherlock data. Historical paths are not confirmation of present file availability.

## Source keys and evidence

Notebook keys below share this repository-relative base:

`recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/`

| Key | File |
|---|---|
| E | `present_figures/IP_GV_K30_dt2_CRT_calibration_and_discovery_KD_simpleQQ_edited.ipynb.md` |
| B | `IP_GV_K30_dt2_CRT_notebook_bundle/IP_GV_K30_dt2_CRT_calibration_and_discovery.ipynb.md` |
| Q | `present_figures/IP_GFP_KD_vs_NTC_control_boxplot.ipynb.md` |
| S | `recovery/raw_downloads/IP_GV_K30_dt2_CRT_notebook_bundle/setup_programDE_ipgv_mamba.sh` (repository-relative, outside that base) |

The companion JSON gives exact paths, blob hashes, notebook cells and line ranges for each evidence record.

## 1. Program-response estimand

The native dictionary is K=30, density threshold 2.0, 100 cNMF replicates. E cell4 L124–201 specifies the selected H5MU. E cell6 L224–271 validates modality alignment and reports 4,095 cells, 16,866 retained RNA genes and 30 programs. E cell7 L389–437 reports 2,849 IP_GFP and 1,246 GV_GFP cells, 16 real targets, 30 NTC guides and 66 real-target guides. Cdkn1a and Notch1 have five guides each; other targets have four.

IP_GFP and GV_GFP are individual mouse/sample IDs. The exported field `condition` contains those IDs, not disease/stimulus conditions. The CRT functions subset by sample only, without subtype restriction (E cell14 L1444–1544). Existing betas therefore are not arterial-specific effects.

The caller prepares `u_ik=max(cNMF.X_ik,1e-8)/sum_l max(cNMF.X_il,1e-8)` before passing usage to the imported helper (E cell7 L347–354). The archived API shows default `test_stat='ols'`, logistic propensity, `bernoulli_index` resampling and `null_method='crt'`. The prepare helper defaults to `eps_quantile=1e-4`, `add_intercept=True` and **`standardize=True`**; only numeric categorization is disabled by the caller (E cell2 L80–116; cell14 L1529–1544).

The actual helper implementation is external and unpinned. Exact CLR epsilon, centering, whether standardization applies to covariates or outcomes, OLS residualization and randomization-statistic formulas remain unresolved. Do not claim absolute natural-log or standardized beta units until inspecting the historically loaded source.

Chosen covariates are mitochondrial/ribosomal percentages and log1p total RNA counts, detected genes, assigned-guide number and guide UMI burden (E cell12 L1327–1427). The caller does not pass each other-target exposure as a covariate. This high-MOI adjusted association does not automatically identify an isolated-target causal effect. The CRT caller supplies all mouse cells; the explicit NTC-positive/target-negative contrast used for KD must not be assumed for the CRT.

E cell24 L2822–2895 names the coefficient `beta_clr` and calculates `approx_relative_log2fc=(30/29)*beta_clr/ln(2)`. This is a compositional coefficient rescaling, not the TeloHAEC weighted-expression log2FC estimand. The native table exports empirical/skew p-values and BH q-values but **no SE, variance, effect covariance or coefficient/SE statistic** (E cell24 L3114–3136).

Do not derive native SE from beta divided by a normal quantile of a CRT p-value, by Stouffer z or by NTC pseudo-group dispersion. The TeloHAEC `SE=log2FC/test_statistic` identity is producer-specific and cannot be transferred here.


## 2. Calibration, controls and filtering

Calibration uses 1,024 randomizations, four NTC guides per pseudo-target, five frequency bins, up to seven groups per ensemble and 20 ensembles (group seed 7, CRT seed 23). Discovery uses 5,000 randomizations (E cell4 L186–201; cell15 L2159–2310). Pseudo-targets reuse guides/cells; their number is not biological replication. Four-guide calibration also does not exactly match the five-guide targets Cdkn1a/Notch1.

The selected variant is `rna_qc_guides`, primary p-value `skew`; empirical values remain exported. BH is within each mouse over every result row, using 1 for missing p during BH only. No significance filter precedes full-table export (E cell22 L2745–2813; cell24 L2864–2893).

The discovery table includes `non-targeting`: GV_GFP program14 is explicitly shown (E cell26 L3258–3269). QQ plotting separately excludes control labels from its real-target series. Keep controls separately for QC, and retain all eligible real-target responses for fitting regardless of FDR or KD success.

The cross-mouse summary computes `z_m=sign(beta_m)*NormalISF(clip(p_m,1e-300,1)/2)` and `z_combined=(z_IP+z_GV)/sqrt(2)`, followed by two-sided p and BH (E cell24 L2897–2947). This exploratory Stouffer combination supplies neither a pooled coefficient nor its SE. The notebook warns that two mice are not a replacement for a larger replicate-level analysis (E cell31 L3595–3604).

## 3. Target-gene knockdown is a separate QC estimand

Count resolution tries layers `counts`, `raw_counts`, `count`, then `rna.X`, requiring sampled nonnegative integer-like values. This does not independently prove raw-count provenance. The library denominator is the row sum of the retained RNA matrix, not `obs.total_counts` (E cell10 L539–615, L737–740).

Pseudobulk CPM equals pooled target-gene counts divided by pooled library counts, times one million. KD is `100*(1-CPM_target/CPM_reference)`. A separate log2FC column uses 0.01 CPM pseudocount. Mean/median log1p cell CPM are supplementary columns, not the KD statistic (E cell10 L617–734, L841–989).

The exposed group has any tested-target guide. The primary reference is NTC-positive and tested-target-negative while allowing other targets; the strict sensitivity reference excludes every real target. Both mouse-specific scopes and `ALL_pooled` are exported (E cell9 L519–530; cell10 L759–839). These are mixed-exposure comparisons.

The 1,000-bootstrap intervals resample target/reference cells and quantify conditional cell-sampling variability, not mouse-to-mouse uncertainty. The pooled bootstrap is not stratified by mouse (E cell10 L633–686). The equal-mouse summary averages finite pseudocount log2CPM ratios and back-transforms; it estimates no biological variance (L1009–1092).

### Missing-feature trap

Missing target genes receive zero counts (E cell10 L817–825), so pseudocount log2FC becomes `log2(0.01/0.01)=0` despite the missing feature. The equal-mouse summary checks only finite log2FC, not `target_gene_found`, support or status (L1021–1046). Q cell10 L696–819 shows Gdf2 absent from the retained RNA feature set and 15 eligible QC genes out of 16.

**Keep Gdf2 target-gene KD missing; do not ingest this zero as a valid effect.** This does not imply that downstream program effects of Gdf2-targeting cells are missing: those are separate observations. Also, the summary's `all_mice_show_reduction` and `direction_concordant` require only one finite mouse, so explicit replicate counts are necessary (E cell10 L1044–1062).

### IP_GFP NTC boxplot

For each target, Q samples exactly its real guide count (four/five) from 30 NTC guides, 100 times. Pseudo-target cells have selected NTC guides; pseudo-reference cells have unselected NTC guides but no selected ones. Both exclude true guides for the measured target gene and permit other perturbations; both measure that same target gene (Q cell10 L499–618).

Each plotted control is mean apparent KD over valid draws, one point per gene. Eligibility requires a found feature, finite KD, at least 10 cells per real/pseudo group and at least 10 valid draws (Q cell4 L167–175; cell10 L590–657). `NTC_control_SD` and percentiles describe reused-cell pseudo-group dispersion, not SE of real KD, program beta or biological variation.


## 4. Artifacts and reuse hazards

All relative output paths below are under:

`/oak/stanford/groups/engreitz/Users/tri/10xPerturbSeq/analysis/250507_ePAH1_NovaSeq/CRISPR_count/IP_GV_unified_sceptre_cnmf_no_celltype/PerturbNMF/results/IP_GV_skcnmf_K30_dt2_0_n100/Evaluation/30_2_0/CRT_notebook/`

| Relative path | Meaning |
|---|---|
| `discovery/rna_qc_guides/{mouse_id}/target_program_CRT.tsv` | Full per-mouse target–program beta/p-values |
| `discovery/rna_qc_guides/cross_mouse_target_program_summary.tsv` | Exploratory Stouffer summary |
| `calibration/{variant}/{mouse_id}/ntc_empirical_pvalues.npy`, `ntc_skew_pvalues.npy`, `crt_null_pvalues.npy` | Calibration arrays |
| Calibration `ntc_*_pvalues_wide.tsv` | Ensemble/group IDs and program p-values |
| `knockdown_estimation/target_gene_KD_all_reference_definitions.csv` | All KD scopes/references |
| `knockdown_estimation/target_gene_KD_NTC_target_excluded.csv` | Primary high-MOI KD |
| `knockdown_estimation/target_gene_KD_NTC_only_sensitivity.csv` | Strict reference sensitivity |
| `knockdown_estimation/target_gene_KD_NTC_target_excluded_equal_mouse_summary.csv` | Equal-mouse pseudocount log-ratios |
| `knockdown_estimation/IP_GFP_target_vs_NTC_control/IP_GFP_target_vs_NTC_control_per_gene.csv` | Paired real/NTC QC |
| Same directory, `IP_GFP_NTC_control_random_draws.csv` | Selected guides and per-draw estimates |

Evidence: E cell15 L2159–2310, cell24 L2950–3136, cell28 L3339–3381, cell10 L997–1111; Q cell12 L827–909. The JSON contains the detailed field schemas.

Baseline and edited CRT notebooks share output directories and return cached files without checking input fingerprints, B, primary p-value or source versions (E cell24 L2966–2976; B cell22 L1668–1671). Preserve historical files and use new fingerprinted output directories.

S L5–12 and L80–101 clones/reuses external `https://github.com/edtnguyen/programDE.git` at `/oak/stanford/groups/engreitz/Users/tri/Tools/programDE`, prints HEAD but does not pin it, and installs editable. It requests Python 3.10; archived output instead shows Python 3.11.14 under `envs/sc-dl` (E cell2 L106–116). Record actual loaded module path/hash, HEAD/dirty state and environment before reproducing statistics.

## 5. Minimum safe fitting adapter

Freeze the native K30 dictionary, aligned inputs and exact helper transformation. Then define whether the estimator reproduces the historical adjusted union association or creates a new co-target-adjusted effect. A changed design gets a new estimator ID.

After verifying the CLR constraint, save an explicit full-rank contrast basis, normally 29 dimensions for 30 CLR components, transforming effects and covariance together. If helper outcome standardization changes the constraint, derive the basis from that verified transform. Do not treat constrained 30-dimensional scores as independent or conceal singularity with jitter.

Estimate all eligible real-target effects per physical mouse and export unshrunk finite coefficients plus sampling covariance and support/rank diagnostics. Shared cells, controls and overlapping exposures require both cross-program and cross-target dependence. Joint influence functions or a joint within-mouse bootstrap can preserve this when the same resamples are used for all targets/programs. Conditional cell sampling remains distinct from biological replication; two mice provide limited information about general between-mouse population variation.

**The existing fitter does not automatically support arbitrary general covariance or a native replicate observation map.** Map uncertainty to supported structures or implement and validate the needed likelihood extension before fitting. A marginal-SE-only analysis must be labeled and qualified as a diagonal working likelihood.

For arterial fitting, exact-ID join the separate provisional subtype annotations and re-estimate within-subtype responses with adequate exposure/reference support. Existing all-cell betas cannot substitute. Labels inferred after perturbation define a selected observed-subtype estimand; avoid interpreting them as fixed pre-perturbation cell identity or causal subtype effects.

Minimum cell data: globally unique cell IDs; physical mouse/sample IDs; aligned Nx30 usage; ordered program IDs and frozen loadings/spectra; binary guide CSR and guide-to-target/control map; all co-target exposures; the listed numeric covariates; inclusion flags and provenance. Counts are needed for KD or alternative RNA-score definitions, but not merely re-estimating frozen-usage coefficients. Verified subtype labels are required for subtype fitting.

Minimum effect data: target/mouse/score IDs; unshrunk coefficient; exact scale, score and estimator identifiers; exposure/reference support; eligibility/missingness reasons; and covariance/factor sidecars with fixed ordering and uncertainty scope. Keep all eligible real responses without FDR/KD filtering and never zero-fill missing observations. Use explicit human–mouse orthology, and keep native program coordinates distinct from TeloHAEC program numbers.

Remaining gates are current Oak availability/hashes, historical helper transform/statistic internals, any separate genuine uncertainty artifacts, co-target/subtype support, biological-condition metadata and backend covariance/replicate compatibility. These are explicit unknowns, not evidence that the underlying cell data are unavailable.

