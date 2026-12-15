# PAH native Perturb-seq: Sherlock fitting campaign handoff

**Updated 2026-12-15. Source audit complete; native biological files and full fitting remain unverified on Sherlock.**

This handoff updates the TeloHAEC K150 campaign using all seven notebooks in the requested `PAH.PerturbSeq` folder. Source repository: `edtnguyen/cc-perturbseq-manuscript-analysis`, branch `curation/figure-reproduction-v1`, pinned at **`e115c2d19eca6c96ced81ffd17b10ea1adef4b23`**. The ordinary-Git text mirrors contain every code/Markdown cell and archived textual outputs; the original notebooks are Git LFS objects. Image outputs were not audited. [source_provenance.json](source_provenance.json) records the original notebook and mirror identities. Notebook hashes are not biological-data hashes.

Start from the existing processed objects. Reuse native K30 usages for the existing cells after identity checks. Exact cNMF regeneration or projection onto new cells requires further producer provenance; source K150 does not imply native K150.

## Read these files

| File | Purpose |
|---|---|
| [native_data_contract.json](native_data_contract.json) | Exact Oak paths, biological units, matrix axes, targets, score definitions, inclusion rules and blockers. |
| [campaign_plan.json](campaign_plan.json) | Stages S00–S08, dependencies, outputs, gates, validation and provisional resources. Some stages require implementation. |
| [fitter_compatibility.json](fitter_compatibility.json) | Prior package identity, implemented source-only model and required native extensions. |
| [audit/preprocessing.json](audit/preprocessing.json), [audit/programs.json](audit/programs.json), [audit/statistics.json](audit/statistics.json) | Detailed findings with exact source paths, notebook cells and line ranges. Each has a Markdown companion. |
| [scripts/preflight_native.py](scripts/preflight_native.py) | Read-only HDF5/annotation inventory and target–mouse–subtype coverage. |
| [schemas/handoff.schema.json](schemas/handoff.schema.json), [scripts/validate_handoff.py](scripts/validate_handoff.py) | Machine validation of this handoff and dependency graph. |
| [verification/preflight_native_verification.json](verification/preflight_native_verification.json) | Synthetic reader tests; not biological-data or posterior validation. |

Use the contract as the interface and the audit JSONs as evidence. Do not substitute a plotting CSV, a newer-looking file or a default-branch notebook without recording and checking a new release.

## What was processed

The unified notebook reads Cell Ranger **filtered-feature** files containing raw UMI values. RNA QC is per mouse: **250 ≤ detected genes < 8,000; RNA UMIs < 50,000; mitochondrial percentage < 15**. R SCEPTRE high-MOI mixture assignment runs on all RNA-QC cells, including cells without detected guides. Only afterward does the notebook retain cells with at least one assigned guide. It applies no cell-type selection or doublet-detection filter at this stage. Combined genes must be detected in at least ten retained cells. RNA `X` and `layers['counts']` remain raw counts. See [audit/preprocessing.md](audit/preprocessing.md).

| Historical quantity | IP_GFP | GV_GFP | Combined |
|---|---:|---:|---:|
| RNA-QC cells | 19,273 | 14,475 | 33,748 |
| Guide-positive cells used for cNMF | 2,849 | 1,246 | 4,095 |
| Multiple assigned guides | 1,549 | 574 | 2,123 |

The combined RNA matrix has 16,866 genes. There are 96 guides: 30 NTCs, five each for `Cdkn1a` and `Notch1`, and four for each remaining target. The 16 real targets are:

`Acvrl1`, `Atp13a3`, `Bmpr2`, `Cav1`, `Cdkn1a`, `Eif2ak4`, `Eng`, `Gdf2`, `Kcnk3`, `Kdr`, `Notch1`, `Smad4`, `Smad9`, `Sox17`, `Tbx4`, `Trp53`.

These are historical outputs, not current file checks or power guarantees. **IP_GFP and GV_GFP are individual mice.** CRT's `condition` field uses those IDs; it does not establish different disease/stimulus conditions. The project specifies a normoxic healthy comparator, but these notebook covariates do not independently map oxygen exposure to the mice. Obtain the sample sheet before encoding physiological context.

## Exact inputs and axes

Native base directory:

```text
/oak/stanford/groups/engreitz/Users/tri/10xPerturbSeq/analysis/250507_ePAH1_NovaSeq/CRISPR_count/IP_GV_unified_sceptre_cnmf_no_celltype
```

The complete absolute paths are in JSON. Principal relative paths are:

| Input | Relative path |
|---|---|
| Raw RNA, covariates, guide matrices | `combined/IP_GFP_GV_GFP_guide_positive_cNMF_input.h5ad` |
| Raw multimodal recovery file | `combined/IP_GFP_GV_GFP_guide_positive_raw_counts.h5mu` |
| Selected programs and RNA | `PerturbNMF/results/IP_GV_skcnmf_K30_dt2_0_n100/Inference/adata/cNMF_30_2_0.h5mu` |
| Separate annotations | `PerturbNMF/results/IP_GV_skcnmf_K30_dt2_0_n100/Evaluation/30_2_0/selected_program_umap/continuous_usage_and_Cdh5/leiden_clustering/IP_GV_leiden_annotated_cell_assignments.csv.gz` |
| Historical CRT | `PerturbNMF/results/IP_GV_skcnmf_K30_dt2_0_n100/Evaluation/30_2_0/CRT_notebook/discovery/rna_qc_guides/{mouse_id}/target_program_CRT.tsv` |

Global cell IDs are `sample_id:original_10x_barcode`. Join annotations by exact IDs, never unprefixed barcodes or row position. If the CSV's named-index export lacks the intended `cell_id` header, reconcile it explicitly; the preflight does not guess the first column.

`cNMF.X` is cell × program usage. Full loadings are `cNMF.varm['loadings']`: rows align with `cNMF.var_names`, columns with **`cNMF.uns['var_names']`**. Do not assume RNA feature order. The workbook's top-300-gene loading export and the four-program plotting CSV do not replace the full dictionary. Preserve all 30 programs.

Guide matrices are cell × guide, with `uns['guide_names']` and `uns['guide_targets']` as column metadata. Target exposure is the union of its guides. Multiple targets can coexist. NTC-positive does not mean pure control: NTC-only requires no real-target assignments. Keep the complete vector. RNA indices can have `make_unique` suffixes; use original symbol/stable gene ID metadata and an audited orthology table rather than uppercasing mouse symbols.

## Arterial scope

The later continuous-usage/Cdh5 notebook provisionally labels Leiden **7** as `Arterial endothelial cells`, with **94/4,095 cells (2.30%)**. Leiden **0** is aCap/aerocyte capillary EC, a different subtype. Clusters 5/10 are marked mixed/doublet; 4/6 need review. Full annotation evidence is in [audit/programs.md](audit/programs.md).

The H5MU is not rewritten with annotations. The four-program plotting CSV is exported before annotation and not rewritten afterward. Use the dedicated annotated-cell table.

Keep all-screened, reviewed blood-endothelial and arterial scopes separate. Existing per-mouse CRT coefficients use all retained cells and cannot become arterial-specific through a label join. Re-estimate subtype effects after checking target–mouse support. Ten exposed and ten unexposed cells is a proposed exploratory floor, not proof of precision. Check each contrast's estimability, overlap, effective sample size and covariance stability. Mark absent/constant targets missing; retain varying co-target exposures. Do not arbitrarily discard collinear active-target terms to force a coefficient.

Labels derive from post-perturbation expression. Effects within observed arterial labels are not automatically total effects on cells that were arterial before perturbation. If support is inadequate, report missing responses or explicitly modeled borrowing; broader EC effects are not substitute arterial measurements.

## Native effect and uncertainty contract

The selected dictionary is **K30, density threshold 2.0, with 100 algorithm repeats**, shared across the two mice. Those repeats are not biological replicates. The CRT notebook floors usages at `1e-8`, row-normalizes them and calls external programDE helpers. It exports `beta_clr`, empirical/skew p-values and BH q-values, but no sampling SE, covariance or coefficient/SE statistic. The helper's recorded default includes `standardize=True`; its historical transformation and residualization are unpinned. The displayed `approx_relative_log2fc` does not establish equivalence to the TeloHAEC score. See [audit/statistics.md](audit/statistics.md).

Do not recover program SEs by inverting CRT p-values, dividing by signed Stouffer z, or using NTC pseudo-group dispersion. TeloHAEC's audited `log2FC/test_statistic` identity is producer-specific. Cross-mouse Stouffer results combine p-values, not effect estimates with sampling SEs. Retain all evaluable real-target effects regardless FDR or KD; separate `non-targeting` rows from biological targets while preserving them for calibration.

### Required first stage

Re-estimate unshrunk effects from frozen cell-level usage and complete guide assignments. A transparent starting score is an explicitly versioned **natural-log CLR**, represented with one deterministic orthonormal 29-dimensional contrast basis. Save its matrix, program order, pseudocount and hashes. This is a new score definition, not an assertion about archived beta units. If old outcomes were scaled per program, undo that scaling or use the actual transformed constraint before comparing them.

Fit an explicit multivariate regression per mouse and eligible population with target-union exposures and prespecified nuisance terms. The default assumes additive, constant conditional effects. Evaluate supported interaction and guide-aggregation sensitivities. Archived nuisance terms are mitochondrial/ribosomal percentages and log1p RNA UMIs, detected genes, assigned-guide count and guide UMIs. Some can be affected by perturbation; their inclusion defines an adjusted estimand and needs sensitivity analysis.

Estimate joint coefficient uncertainty using shared within-mouse resamples or an audited influence function across targets and programs. Reused cells and co-exposures create cross-target/program dependence. Cell resampling is conditional on measured mice and sampling assumptions; it does not estimate a population distribution of animals from two mice.

CLR29 removes a structural sum constraint, but scarce subsets can have additional constant directions or limited residual/bootstrap rank. Inspect rank and PSD explicitly. Singular sampling covariance does not necessarily invalidate an integrated biological likelihood; the backend may need extension or a documented approximation. Do not silently add jitter to declare every direction independently observed.

Preserve per-mouse estimates. An explicit equal-mouse aggregate of responses eligible in both mice estimates the finite average of these two mice, with full sampling covariance propagated. A shared native response with mouse deviations is a separate repeated-observation model requiring implementation and variance-prior sensitivity. Do not silently cell-weight results or treat mouse IDs as disease conditions.

### Knockdown QC trap

The KD helper replaces an absent feature with zero counts. Its pseudocount can then produce finite zero log-fold change, which the equal-mouse summary accepts without all eligibility checks. Archived output flags **Gdf2** as absent from retained RNA features.

Require `target_gene_found`, valid group counts, an accepted status and meaningful positive reference expression. Missing Gdf2 KD stays missing; otherwise eligible Gdf2 program responses stay in the campaign. KD bootstrap intervals and NTC pseudo-guide dispersion are not program SEs. Do not rescale program coefficients by KD without an explicit measurement model.

## Existing fitter and necessary changes

The prior `pahscalable` v0.1.0 ZIP was restored and its SHA256 verified in this audit. It is **not stored in this manuscript repository**. Its filename, hash, API and historical validation are in [fitter_compatibility.json](fitter_compatibility.json). Restore the approved artifact or verify the existing project copy; do not assume a similarly named package matches it.

The architecture is a **CPU Bayesian Gaussian factor model over perturbation effects**, with latent responses and specified measurement-error factors analytically integrated. It is not a transformer or cell-level neural encoder. TeloHAEC contributes 150 fixed programs × three contexts; mouse K30 is a separate response space. Align perturbed targets through pinned orthology, then learn cross-domain response structure. Matching program numbers is unnecessary and unjustified.

Generic `ResponseDataset` accepts labeled coordinates, but the current `prepare` CLI is TeloHAEC-only. The error API uses fixed coordinate-factor designs with target-specific scalar scales. It does not directly accept arbitrary native covariance or a general replicate observation map. A native importer and validated covariance/replicate handling are still required. Supplying total marginal SE² plus factors with the same diagonal would double-count uncertainty.

The original exploratory source priors (`loading_sd=0.02`, residual mean `1e-4`) are not universal CLR priors. Set native scales from training-only information. Begin native comparisons with low-rank, strongly regularized transfer and simple baselines. Sixteen measured targets do not establish the ability to train a large neural transfer model.

The Dec 7 source qualification demonstrated execution, not scientific acceptance: two short chains failed Rhat/ESS, and their oxLDL preview performed worse than the zero baseline. Complete source qualification independently while preparing native inputs. Functional-endpoint, genetics, native sign-block and acquisition routines are not ported. RNA predictions alone do not establish functional roles or drug benefit.

### Holdout prediction must distinguish biological response from shared noise

The current `conditional_moments`, `conditional_factors` and `sample_effects` APIs return latent biological responses. With correlated measurement errors, a held-out observed coefficient has a conditional noise mean and cross-covariance terms. Adding its total SE² to latent posterior variance is generally wrong.

Implement and test observed-coefficient prediction against a tiny dense Gaussian reference using the full covariance C: mean `C_HT @ solve(C_TT,y_T)` and covariance `C_HH - C_HT @ solve(C_TT,C_TH)`, then integrate parameter uncertainty. Training likelihood must omit/marginalize held-out observations. Distinguish this benchmark from latent-response prediction and an independent new measurement of the same finite estimand. Give baselines the same noise treatment so shared-noise prediction is not presented as biological transfer.

## Sherlock execution

### 1. Establish the checkout and environment

Use an isolated worktree for the delivered handoff branch; preserve dirty user work. Record its `git rev-parse HEAD` and the analysis-source revision separately. Read live `/etc/agents/AGENTS.md` and `/etc/agents/policy.md` if present. This audit did not access those files. Follow actual local rules for allocations, submission and polling; select the real account/partition locally. Read/count matrices, hash large files and run inference on a compute allocation.

Capture actual module paths, environment/package versions, Git HEAD, **dirty diffs and source hashes** for programDE/PerturbNMF/sk-cNMF/R sceptre, and stored `rna.uns['perturbnmf_preparation']`. Recovered setup scripts use editable checkouts and patch sources; do not rerun them merely to inspect data. Seven referenced preparation/Slurm helper scripts are absent from the archive. The documented setup and recorded execution environments also differ.

Reuse frozen usage for the same cells. Before projecting new normoxic/other cells, recover exact spectra, feature selection, normalization and projection code, then reproduce original-cell usage. Full loadings alone are not the complete historical projection recipe.

### 2. Validate the handoff and run preflight

From the delivered repository worktree, in the chosen Python environment:

```bash
export HANDOFF_DIR="$PWD/docs/pah_fitting_campaign"
python "$HANDOFF_DIR/scripts/validate_handoff.py" --handoff "$HANDOFF_DIR"
python -m unittest discover -s "$HANDOFF_DIR/scripts" -p 'test_preflight_native.py' -v
```

The reader needs Python 3.10+, NumPy, SciPy and h5py; the handoff validator additionally needs `jsonschema`. Use a suitable existing environment or a separate one, preserving the producer environment. Tested versions appear in the verification receipts.

Choose a new campaign directory outside upstream inputs. This suggested path is **new and not verified on Sherlock**:

```bash
export CAMPAIGN_ROOT="/oak/stanford/groups/engreitz/Users/tri/pah_fitting_campaigns/2026-12-15_ip_gv_k30"
python "$HANDOFF_DIR/scripts/preflight_native.py" \
  --contract "$HANDOFF_DIR/native_data_contract.json" \
  --output "$CAMPAIGN_ROOT/preflight_001"
```

`--base-root /actual/replacement/base` explicitly relocates only the native base prefix. `--full-hash` additionally streams all enumerated regular files; inspect intended paths and budget the I/O first. Inputs open read-only and output must be a new directory.

Outputs are `receipt.json` and `mouse_target_subtype_coverage.tsv`. The reader verifies bounded metadata/program/guide blocks, axes, raw nuisance covariates and annotation joins. It never reads the complete RNA count matrices. It does not prove raw-count provenance, target-effect eligibility, historical producer identity or model validity.

**Exit 0 means all-cell input checks passed, not readiness to fit.** Missing annotation can still leave `arterial_input_contract=false`. The reader always sets `native_fitting_ready=false`. Inspect receipt gates instead of relying on scheduler `afterok` alone. Unavailable counts are empty TSV fields with an unavailable status; numeric zero is an observed zero.

If historical counts differ, identify the release and update provenance deliberately; do not drop cells to reach the old number. If a canonical file is absent, use documented recovery inputs only through a separately verified adapter.

### 3. Complete source qualification and native preparation

S01 native inventory and S05 source qualification can run independently after environment setup. Missing fitter code must not block a native metadata inventory, and annotation gates apply only to subtype analyses.

Source commands already exist in the prior package: `download-k150`, `prepare`, `map`, `fit`, `diagnose`, `score`, `predict`. Verify its release checksums and use its source configs and four-chain Slurm script with distinct outputs/seeds. Its one-CPU, 4-GB, 24-hour-per-chain request is a starting allocation, not a measured convergence guarantee. Keep BLAS threads at one and require matching data/config signatures for resume.

For native work, complete S02–S04: fixed score/orthology/population definitions; unshrunk effects and joint covariance; compatible importer/backend and numerical verification. **No native `prepare` or full native fit command is implemented by this handoff.** Implement these steps before supplying native observations to the model.

### 4. Validate transfer, then refit

Hold out each native target across **both mice and all native scores**, retaining its source observations. Use leave-target-out or predeclared target folds over the eligible panel. Random cell splits answer a different question. Tune only with training targets or prespecify regularization.

Compare zero, training-only mean and simple regularized source-to-native baselines. Report per-target errors, interval coverage and predictive scores with the correlated-noise treatment above. Frozen cNMF and labels make this a transductive representation benchmark. Mouse holdouts are useful sensitivity checks, not a substitute for target holdouts or proof of animal-population generalization.

Start with four independent chains and inspect covariance invariants, residual variances, log density and scientific response summaries. Initial screen: Rhat < 1.01, bulk/tail ESS ≥ 400, no post-warmup divergences or nonfinite transitions. These are screening rules, not proof of biological correctness. Validate prediction against baselines before the final all-observed refit.

### 5. Preserve receipts and blocked states

Each stage needs input/code/config hashes, seeds, environment, job IDs/dependencies, exit/diagnostic state and output manifests. Use new fingerprinted output directories. Baseline and edited CRT notebooks share paths and often cache by file existence without checking changed inputs/configs.

Follow live scheduler policy. Do not duplicate pending jobs, busy-poll unattended, or retry failed jobs without diagnosis. Preserve failures as failures. S08 endpoint/genetics/acquisition work remains a separate implementation requiring its own data and validation; a response fit is not a validated 150+100-gene selection or causal drug ranking.

## Suggested Codex task

> Read `docs/pah_fitting_campaign/CODEX_HANDOFF.md`, `native_data_contract.json`, `campaign_plan.json` and `fitter_compatibility.json`. Follow live Sherlock policy, preserve upstream inputs/historical outputs and use an isolated worktree. Begin S00/S01; restore and qualify the source fitter in parallel when available. Inspect preflight JSON gates and target–mouse–subtype coverage. Implement the native effects/covariance and compatible adapter required by S02–S04, with explicit score units, orthology, co-perturbation design, mouse handling and numerical tests. Continue validation/fitting only for scopes that pass recorded gates. Do not convert CRT p-values to SE, confuse aCap with arterial, zero-fill missing effects or claim functional benefits from RNA prediction. Leave machine-readable receipts and a precise blocked-state report for unavailable prerequisites.

This handoff completes the source audit. Current Oak file identity, sample metadata, native uncertainty, backend compatibility, convergence and predictive acceptance remain execution-stage requirements.
