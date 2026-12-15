# Native PAH preprocessing and storage audit

Audited repository `edtnguyen/cc-perturbseq-manuscript-analysis` at commit `e115c2d19eca6c96ced81ffd17b10ea1adef4b23`, branch `curation/figure-reproduction-v1`. The full machine-readable contract is in `preprocessing.json`. Evidence identifiers below resolve there to exact repository paths, 1-based line spans, notebook cell indices and pinned source URLs.

This was a source audit. No notebook was executed, no biological data matrix was downloaded, and no Sherlock path was accessed. Recorded notebook outputs provide evidence of historical reads/writes; they do not prove current availability or unchanged content. The notebook mirror SHA-256 values fingerprint archived notebooks, not the data files.

## Main findings

The native experiment is a **16-gene panel with 96 guide features**, including 30 non-targeting guides. The selected native representation has **30 cNMF programs**, density threshold **2.0**, and **100 algorithm replicates**. These algorithm replicates are distinct from the two mice. The raw combined cNMF input and downstream K30 H5MU both show **4,095 cells**, split into **2,849 IP_GFP** and **1,246 GV_GFP**, with **16,866 RNA genes**. [P19–P20, C01, C04–C06]

The preprocessing deliberately applies **no cell-type filter**. The 4,095 cells are all RNA-QC-passed cells with at least one SCEPTRE-assigned guide. This is not an arterial-only matrix. A separate agent audits later figure-derived provisional arterial annotations; any native arterial likelihood must join those annotations explicitly by cell ID. [P01, P13, P17]

`IP_GFP` and `GV_GFP` are individual mice according to both the user's clarification and the notebook's language. The baseline CRT calls these values `condition`, but it runs separately within each mouse. Healthy/normoxic status is a user assertion supplied to this audit, not an exposure field established by these two focal notebooks. Preserve mouse identity as the animal replicate; do not create disease contexts from these two strings. [P01, C07, C19]

## Historical cell accounting

| Stage | IP_GFP | GV_GFP |
|---|---:|---:|
| Cell Ranger filtered feature matrix | 19,508 | 14,650 |
| RNA QC passed | 19,273 | 14,475 |
| At least one raw guide UMI | 10,094 | 4,168 |
| At least one SCEPTRE-assigned guide | 2,849 | 1,246 |
| Exactly one assigned guide | 1,300 | 672 |
| More than one assigned guide | 1,549 | 574 |

These are recorded notebook counts [P07, P15], not fresh estimates. Combined, 2,123/4,095 cells carry multiple assigned guides; the maximum is 12, with mean 2.2515. Preserve the complete assignment matrix. An NTC assignment is not automatically an exclusive NTC-only cell: no such exclusivity filter occurs here. [P12–P13, P19–P20, C06]

## Exact preprocessing

Each sample is read with `scanpy.read_10x_h5(..., gex_only=False)` from its `filtered_feature_bc_matrix.h5`. Thus “raw counts” means unnormalized UMI values in a Cell Ranger filtered-cell matrix, not unfiltered droplets or FASTQ. RNA and Guide Capture features are separated by feature-type metadata. RNA `var_names` use symbols and `var_names_make_unique()`; original symbols and gene IDs remain in `var`. Guide IDs prefer stable 10x feature IDs, with feature-name fallback. [P04]

RNA QC is computed independently per mouse from Gene Expression counts. Cells must have 250 ≤ detected genes < 8,000, total RNA counts < 50,000 and mitochondrial fraction < 15%. Ribosomal and hemoglobin fractions are computed but are not filtering criteria. No clustering, cell-type selection or doublet detector appears in this focal preprocessing. Guide features with zero summed UMIs after RNA QC are removed; zero/low-guide cells remain for fitting the SCEPTRE assignment mixture. [P02, P04–P05]

R SCEPTRE uses `moi="high"`, guide assignment `method="mixture"`, separate runs for the two mice, and `get_grna_assignments(..., apply_cellwise_qc=FALSE)`. It receives all RNA-QC-passed cells, not only guide-positive cells. Original barcodes are retained through R transfer. SCEPTRE's guide-by-cell matrix is written with separate guide and barcode name files, then explicitly reordered and transposed to cell-by-guide on return to Python. Missing dimension names are restored from the exact import matrices after shape checks. [P08–P12]

Every guide must map to a target. Embedded metadata takes priority (`grna_target`, `target_gene_name`, `intended_target_name`, `target`). The optional fallback is `IP_GFP/crispr/ePAH1_gRNA.csv`; its actual use is not demonstrated by outputs. NTC variants are canonicalized to `non-targeting`. Do not parse guide IDs to infer target symbols: many guide IDs are uppercase while target metadata uses mouse symbols. [P02–P04]

The code saves per-mouse all-QC objects before filtering to at least one assigned guide. Global IDs become `sample_id:barcode` after assignment; `obs["barcode"]` remains the original barcode. Combined RNA and guide matrices use an outer join with zero filling, and the guide modality is explicitly reordered to the RNA cell order. Genes are finally filtered once across both mice, requiring detection in at least 10 combined guide-positive cells. RNA X and its `counts` layer remain raw. [P13–P17]

## Target panel

| Target | Guides |
|---|---:|
| Cdkn1a | 5 |
| Notch1 | 5 |
| Acvrl1 | 4 |
| Bmpr2 | 4 |
| Cav1 | 4 |
| Eif2ak4 | 4 |
| Eng | 4 |
| Atp13a3 | 4 |
| Gdf2 | 4 |
| Kcnk3 | 4 |
| Smad9 | 4 |
| Kdr | 4 |
| Sox17 | 4 |
| Tbx4 | 4 |
| Smad4 | 4 |
| Trp53 | 4 |
| non-targeting | 30 |

These are guide-feature counts in the stored matrix, not counts of perturbed cells or verified effective guides. [P20, C06]

## Storage contract

The common preprocessing root is:

```
/oak/stanford/groups/engreitz/Users/tri/10xPerturbSeq/analysis/250507_ePAH1_NovaSeq/CRISPR_count/IP_GV_unified_sceptre_cnmf_no_celltype
```

| Relative path | Role and recorded schema |
|---|---|
| `{mouse}/rna_after_expression_qc_all_cells.h5ad` | All RNA-QC cells; raw RNA, 33,696 genes, original barcode index |
| `{mouse}/guide_after_expression_qc_all_cells.h5ad` | Same cells/order; raw guide UMIs, 96 guides |
| `{mouse}/sceptre_transfer/` | Raw gene×cell and guide×cell Matrix Market files, exact name lists, guide-target CSV |
| `{mouse}/sceptre_assignment/` | Assignment RDS, guide×cell assignment MTX, exact name lists, assignment CSVs and `R_sessionInfo.txt` |
| `{mouse}/{mouse}_all_qc_with_sceptre.h5mu` | RNA/guide modalities with assigned and unassigned QC-passed cells; raw barcodes |
| `{mouse}/{mouse}_guide_positive.h5mu` | Guide-positive subset, global sample-prefixed IDs; before combined 10-cell gene filter |
| `{mouse}/grna_assignments.csv` | `sample_id, barcode, grna_id, grna_target, guide_umi_count`; one row per assigned cell-guide pair |
| `combined/IP_GFP_GV_GFP_guide_positive_raw_counts.h5mu` | Canonical RNA+guide multimodal object: 4,095 cells; 16,866 genes and 96 guides |
| `combined/IP_GFP_GV_GFP_guide_positive_cNMF_input.h5ad` | RNA X is raw float32 CSR; includes cell×guide and cell×target matrices and aligned name arrays |
| `combined/IP_GFP_GV_GFP_guide_modality.h5ad` | Raw guide counts, binary SCEPTRE assignments and masked assigned counts |
| `combined/IP_GFP_GV_GFP_guide_positive_cell_metadata.tsv` | Cell metadata with sample-prefixed ID index |
| `combined/IP_GFP_GV_GFP_guide_metadata.tsv` | Guide metadata, including `grna_id` and `grna_target` |
| `combined/IP_GFP_GV_GFP_grna_assignments_long.csv` | Combined long assignments; join on sample ID plus original barcode |

The JSON expands all paths, includes expected schemas, and grades evidence separately for printed saves, successful re-reads, code in completed cells, and code-only references. Current availability is false/unverified for every data path. [P06, P09, P13–P20]

Guide matrices in RNA are `obsm["guide_counts"]`, `obsm["guide_assignments"]`, and `obsm["assigned_guide_counts"]`, with 96 columns in `uns["guide_names"]` order. Target matrices are `obsm["target_assignments"]` (binary union of assigned guides) and `obsm["target_assigned_guide_counts"]` (summed assigned UMIs), with 17 columns in `uns["target_names"]` order. Never sort these labels separately from their matrices. [P11, P16, P20]

## Selected native program scores and baseline CRT

The recorded selected file is:

```
<preprocessing root>/PerturbNMF/results/IP_GV_skcnmf_K30_dt2_0_n100/Inference/adata/cNMF_30_2_0.h5mu
```

Its recorded modalities are RNA (4,095×16,866) and cNMF (4,095×30). RNA and cNMF cell order are asserted identical. It retains `cNMF.varm["loadings"]`, guide metadata and assignments, and RNA `uns["perturbnmf_preparation"]`. Those metadata and loadings must be fingerprinted and inspected on Sherlock. This is a common K30 dictionary used for both mice; it has no established direct program-index correspondence to the TeloHAEC K150 dictionary. [C01, C03–C05]

The baseline CRT caller checks usage is finite/nonnegative, replaces each element by its maximum with 1e-8, and row-normalizes before storing it as `obsm["cnmf_usage"]`. It then subsets by mouse and calls external `prepare_crt_inputs`. The notebook labels the returned coefficient `beta_clr`. The exact producer's later CLR transform, residualization and coefficient implementation are not in this pinned manuscript archive; do not reconstruct them from the label alone. [C02, C05, C08, C13]

The archived baseline selected `rna_qc_guides`: mitochondrial/ribosomal fractions plus log1p RNA UMI total, detected genes, assigned-guide count and total guide UMIs. Calibration uses NTC pseudo-targets and 1,024 resamples; discovery uses 5,000 and selects skew-calibrated p-values. It writes per-mouse `target_program_CRT.tsv` tables beneath `Evaluation/30_2_0/CRT_notebook/discovery/rna_qc_guides/{mouse}/`, and an exploratory signed-Stouffer cross-mouse summary. Its exported schema has effect coefficients and p/q-values but **no standard errors or joint sampling covariance**. The separate edited CRT/KD notebook audit determines whether subsequent settings should be preferred; these baseline values are not automatically the new campaign default. [C03, C07–C19]

## Required campaign updates

1. **Preflight exact files on Sherlock.** Read the final H5MU and raw H5AD headers, fingerprint files and selected dictionary, verify the 4,095-cell order, 96 guide columns, 17 target labels and per-mouse cell counts. Do not overwrite historical data to repair metadata.
2. **Recover animal and population metadata.** Preserve two animal IDs and the user's normoxia annotation. Join downstream cell-type labels by global cell ID and report unjoined cells. Cells and cNMF replicates are not animal replicates.
3. **Retain high-MOI structure.** Use full binary assignments and target unions, preserve control co-assignment, and keep guide burden/co-target structure available for effect estimation.
4. **Freeze the native K30 dictionary and score scale.** Do not regenerate or substitute K150 merely because TeloHAEC uses K150. A native-to-source program mapping requires its own validated construction.
5. **Resolve the missing producer implementation.** The setup shell clones `edtnguyen/programDE` without pinning a commit and installs it editable. It requests Python 3.10, while saved CRT execution reports Python 3.11.14 and `sc-dl` paths. Capture the actual imported module paths, source hashes, Git HEAD, environment versions, `R_sessionInfo.txt` and `perturbnmf_preparation` on Sherlock. [C02, C20, D01–D02]
6. **Do not assume a complete cNMF training recipe.** Pilot/stage2 submit shells reference seven `.sbatch` helper files absent from the pinned repository tree. The raw input and final dictionary have historical evidence, but the exact preparation/training bridge remains unresolved. [D03–D04]
7. **Export valid uncertainty for fitting.** CRT p-values, NTC null p-value arrays and signed-Stouffer summaries are not effect SEs/covariances. Do not invert p-values to fabricate uncertainty. Native likelihood remains gated until the estimator, uncertainty and compatibility with the restored fitter are specified.
8. **Validate cached results by content.** The baseline notebooks reuse output files on existence checks; they do not require matching data/code/parameter hashes. A full campaign needs those fingerprints before accepting a cache. [C09, C15]

The restored `pahscalable` fitter's fixed low-rank factors plus per-target scales are not an arbitrary per-target covariance interface. This audit supplies provenance and input contracts; it does not claim that native sampling covariance is already supported by that API.
