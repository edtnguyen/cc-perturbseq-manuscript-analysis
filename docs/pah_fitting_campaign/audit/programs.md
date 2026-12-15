# Native cNMF programs and cell annotation audit

Source: `edtnguyen/cc-perturbseq-manuscript-analysis`, branch `curation/figure-reproduction-v1`, pinned commit `e115c2d19eca6c96ced81ffd17b10ea1adef4b23`. This audit reads the recovered notebook text exports and one supporting workbook consumer. It does not execute notebooks or establish that paths still exist on Sherlock.

## Findings that change the fitting campaign

**The native representation is the complete K=30 cNMF model, not the four programs in the figures.** Both UMAP notebooks load `IP_GV_skcnmf_K30_dt2_0_n100/Inference/adata/cNMF_30_2_0.h5mu`. Saved output shows 4,095 cells, 16,866 RNA genes, and 30 program columns with names `"1"` through `"30"`. The two modalities share the exact cell order. This is a joint IP_GFP/GV_GFP model; the producer population did not apply a cell-type filter (see preprocessing fragment). [Model input and saved dimensions](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs.ipynb.md#L533-L718)

The H5MU program dictionary is `cNMF.varm["loadings"]` with shape **K × number of source genes**. Row names come from `cNMF.var_names`; the gene axis comes from **`cNMF.uns["var_names"]`**, not automatically from `rna.var_names`. The supporting workbook explicitly validates those axes. Its exported `Program_loadings_long.tsv.gz` contains only the top 300 genes per program by default. Use the complete H5MU matrix for program comparisons or any projection. The consumer establishes storage orientation; it does not establish the original loading normalization, cNMF preprocessing, or exact projection recipe. [Loading contract](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/raw_downloads/IP_GV_K30_dt2_workbook_bundle/build_ip_gv_k30_dt2_workbook.py#L245-L334)

**Arterial cell annotations are available as a separate, provisional table.** The continuous-usage/Cdh5 notebook contains additional clustering and annotation cells after the initial plots. Code cell 23 assigns cluster `"7"` to **Arterial endothelial cells**. Saved output reports **94 / 4,095 cells (2.30%)**. Cluster `"0"`, with 1,203 cells, is **aCap / aerocyte capillary EC** and must not be mistaken for arterial EC. These are pooled counts across the two mice; per-mouse and per-target arterial supports require the actual cell-level join. [Annotation mapping](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L2057-L2138) [Historical counts](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L2584-L2622)

The raw H5MU printed in the notebook does not contain these later cell-annotation fields. The notebook writes a separate annotated-cell CSV and annotation-key CSV, without rewriting the H5MU. The four-program plotting CSV is exported before clustering/annotation and is not rewritten afterward. Therefore a subtype adapter must read the dedicated annotation file, verify one row per full cell identifier, and join it to the frozen H5MU. [Annotated table export](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L2485-L2510) [Plot-table export](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L769-L783)

**The existing CRT outputs are not arterial-specific merely because these annotations now exist.** The CRT notebook uses mouse subsets of the all-cell analysis object. Filtering to arterial EC or a reviewed endothelial population requires new effects for that population. With only 94 historical arterial cells before target/control subdivision, the campaign must first produce a mouse × subtype × target support report and leave unidentifiable effects missing. A shared covariance model can stabilize supported estimates; it cannot turn absent treated/control observations into independent evidence.

**Guide co-assignment is common.** The IP_GFP guide histogram records 2,849 cells, a mean of 2.374868 assigned guides, median 2, and 54.37% of cells with more than one guide (range 1–12). This is guide count, not necessarily distinct perturbed-gene count; multiple guides can target the same gene, and non-targeting guides also count. The first-stage effect model needs explicit guide-to-target aggregation and co-perturbation handling. [Histogram and summary](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/IP_GFP_assigned_guides_per_cell_histogram.ipynb.md#L375-L414)

## Native cell subtype contract

All labels below are explicitly described as **provisional** in the source. The confidence column is copied from the manual annotation dictionary; it is not an independently validated classifier accuracy estimate.

| Leiden | Annotation | Historical cells | Source recommendation |
|---|---|---:|---|
| 0 | aCap / aerocyte capillary EC | 1203 | retain |
| 1 | gCap / general capillary EC | 1185 | retain |
| 2 | aCap-gCap intermediate capillary EC | 589 | retain |
| 3 | Activated venous endothelial cells | 348 | retain |
| 4 | Mesenchymal-like / EndMT-like endothelial cells | 200 | review doublet and QC metrics |
| 5 | AT2-like epithelial mixed/doublet cluster | 176 | exclude from primary endothelial analysis |
| 6 | Contractile mural-like / pericyte-like endothelial cells | 122 | review doublet and QC metrics |
| 7 | Arterial endothelial cells | 94 | retain |
| 8 | Cycling endothelial cells | 68 | retain as cell state |
| 9 | Lymphatic endothelial cells | 63 | analyze separately when appropriate |
| 10 | Myeloid-endothelial mixed/doublet cluster | 47 | exclude from primary endothelial analysis |

The clustering starts from the RNA count layer, filters genes detected in fewer than three cells, normalizes to 10,000 counts per cell, and applies log1p for marker testing. In the saved run, PCA came from `cNMF.obsm["X_pca"]`; clustering used up to 30 PCs, 15 neighbors, Leiden resolution 0.5, and random seed 14. Cluster-vs-rest marker tests use Wilcoxon, followed by a display filter of log fold change >0.25, adjusted p<0.05, and excluded technical-gene prefixes. These are **cluster annotation tests**, not perturbation effect estimates. [Clustering parameters](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L1219-L1227) [Clustering and marker analysis](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L1356-L1649)

Since labels come from post-perturbation transcriptional profiles, subtype-conditional responses require an explicit estimand: a perturbation may change assignment to a state. Freeze and document annotation rules, then assess label stability. This is a modeling implication of the pipeline, not an additional result demonstrated by these notebooks.

## Exact native annotation paths

All paths below are relative to:

```text
/oak/stanford/groups/engreitz/Users/tri/10xPerturbSeq/analysis/250507_ePAH1_NovaSeq/CRISPR_count/IP_GV_unified_sceptre_cnmf_no_celltype/PerturbNMF/results/IP_GV_skcnmf_K30_dt2_0_n100/Evaluation/30_2_0/selected_program_umap/continuous_usage_and_Cdh5/leiden_clustering
```

| File | Contents and use |
|---|---|
| `IP_GV_leiden_annotated_cell_assignments.csv.gz` | Full cell ID; Leiden; cell_annotation; cell_annotation_short; annotation_confidence; analysis_group; annotation_recommendation. Join mouse/sample from H5MU or cluster table. |
| `IP_GV_leiden_annotation_key.csv` | Leiden-to-label dictionary, confidence, analysis group, recommendation, historical count and fraction. |
| `IP_GV_leiden_cluster_assignments.csv.gz` | Cell ID; Leiden; sample; UMAP coordinates; available RNA/guide QC columns. |
| `IP_GV_leiden_cluster_sample_composition.csv` | Leiden; sample; number of cells; within-cluster fraction. |
| `IP_GV_leiden_clustering_parameters.json` | Actual count/PCA source and clustering parameters. |
| `IP_GV_leiden_top_markers_for_annotation.csv` | Filtered marker table for review of provisional annotations. |
| `IP_GV_leiden_DE_all_genes.csv.gz` | Complete cluster-vs-rest DE results; not treatment-response data. |

The intended annotated-cell identifier column is `cell_id`, produced through `reset_index().rename({"index": "cell_id"})`. Check the actual CSV header: if the underlying AnnData index has another name, that operation may retain that name. Do not silently align by row position or a barcode stripped of the sample prefix.

## Program labels and scales

The four selected programs are P15 (endothelial homeostasis/angiogenesis), P9 (vascular migration/BMP–TGFβ/angiogenesis), P6 (inflammatory adhesion/ECM), and P12 (sGC–cGMP/contractile remodeling). These are presentation labels and a display subset. The dominant-program plot takes argmax across all 30 programs; default minimum usage is absent. Saved counts dominated by these four programs total 377 cells. This is not an endothelial or arterial inclusion rule. [Selection definition](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs.ipynb.md#L158-L179) [Dominant-program computation](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs.ipynb.md#L596-L625)

The continuous plot reads `cNMF.X` directly, clips negligible numerical negatives to zero, and uses 99th-percentile **color** clipping only. Cdh5 is log1p of per-cell CP10K marker expression when counts are available. Neither the plot scores nor Cdh5 values are the same object as the separately row-normalized/CLR-transformed program outcomes in CRT. The effects-statistics fragment documents that transformation. [Usage reader](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L628-L643) [Cdh5 calculation](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/sherlock_notebook_text/oak/stanford/groups/engreitz/Users/tri/CodeBase/programDE/notebooks/PAH.PerturbSeq/present_figures/umap_IP_GV_prioritized_programs_continuous_usage_CDH5.ipynb.md#L444-L488)

Preserve native K30 and source TeloHAEC K150 as separate measured coordinate blocks. Do not align native and source program numbers, pad native arrays to K150, or limit learning to the four illustrated programs. If coupling program dictionaries through gene similarity, use a documented mouse–human orthology map and the complete gene-loading axes. Program labels and UMAP position do not prove a physiological functional role.

## Provenance and gating

The cNMF producer bridge is incomplete in the pinned repository: pilot/stage2 submitters reference missing helper scripts. The preprocessing fragment records that gap. Before recreating programs or projecting new normoxic/other cells, recover the actual preparation and cNMF commands, software commits, normalization settings, selected dictionary, and artifact checksums on Sherlock.

For a first fit using the existing object, gate on exact artifact identity, full program and guide axes, matched cell sets, actual counts, provisional-annotation handling, effect scale, and supported uncertainty. Fixed dictionaries fitted using all analysis cells make subsequent held-out response evaluations conditional on a fixed/transductive representation unless the dictionary itself is refit inside training folds.

The full machine-readable audit is `programs.json`, with evidence kinds, pinned source paths, source line/cell anchors, complete annotation dictionary, artifact schemas, and campaign requirements.


## Additional environment evidence

The Stage 2 environment script names local checkouts at `/oak/stanford/groups/engreitz/Users/tri/Tools/PerturbNMF` and `/oak/stanford/groups/engreitz/Users/tri/Tools/sk_cNMF_perturbnmf`. It installs sk-cNMF editable and patches several PerturbNMF files in place for CPU imports and dense-array compatibility. Thus `git HEAD` alone is insufficient provenance: collect `git status`, dirty diffs, exact source/function hashes, package export, and full runtime configuration. The setup script itself is not evidence that every line ran in the historical final K30 job, and should not be executed merely to inspect the data. [Environment and patching source](https://github.com/edtnguyen/cc-perturbseq-manuscript-analysis/blob/e115c2d19eca6c96ced81ffd17b10ea1adef4b23/recovery/raw_downloads/IP_GV_PerturbNMF_stage2_before_K_selection/setup_ip_gv_perturbnmf_stage2_env_mamba.sh#L5-L199)

A bounded initial campaign can reuse frozen K30 usages for the existing cells after artifact/axes/transform checks. New-cell projection needs the original spectra type, normalization, HVG selection, and projection recipe. These exact training choices are not established by the focal source; the workbook is a consumer and another experiment's generic projection code is not a substitute. Reproduce original-cell projection before using the dictionary for new normoxic or other cells.
