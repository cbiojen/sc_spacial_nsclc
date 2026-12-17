# scRNA-seq half (E-MTAB-13526): a clean reproduction of cvejic-group/lung `scRNA-Seq/`

Edit `sc_config.py` (`PROJECT`, `SC_RAW_DIR`, `ANNOTATED`), then run `run_scrna.sh` or the steps one by one.
The results tree reuses the authors' folder names (`DEA/DEG_pseudobulk_Manos/...`, `CellPhoneDB/...`,
`_FIGURES/STable_2/...`), so the ported R scripts find their inputs without further edits.

## Two routes

**Route A: rebuild the objects from the per-sample matrices.** It checks that the preprocessing reproduces.

| Step | Replaces (repo) | What it does |
|---|---|---|
| A0_emptydrops.R | `0_emptyDrop/run_EmptyDrop.R` | Only if the deposited matrices are unfiltered (A1 stops and tells you). FDR ≤ 0.001 and UMI ≥ inflection point. |
| A1_merge_qc.py | `1_mergingAndQualityControl/*`, `Functions/load10XSanger` | Per-sample loader filters, outer merge, QC (180–6000 genes, 400–100k UMIs, <20% MT, genes in ≥10 cells), Scrublet, cell cycle |
| A2_batch_correct.py | `2_batchCorrection/run_hvg_pca_harmony.py` | Drops Donor 3. Per environment: CP10k + log, batch-aware HVGs, scale, PCA, Harmony on 15 PCs (key `batch`) |
| A3_cluster_and_match.py | `3_clustering/run_clustering_heatmap.py` + new | Leiden (res 1), markers. Then matches each rebuilt sample to a published `patient_sample` by barcode overlap, copies the published labels, and labels unmatched cells by kNN |

The published labels (`Cell types v25` tumour, `v12` healthy/background) came from manual subclustering rounds
(`run_subclustering_heatmap.py` + hand-edited `merging_dict.py`; only one example dictionary is in the repo).
No code can regenerate them, so A3 measures agreement instead:
- `match_report_<env>.csv`: % of published cells recovered per sample.
- `leiden_vs_published_<env>.csv` and the ARI: how your clusters line up with the published labels.

**Route B: the paper's analyses, run from the deposited annotated objects.**

| Step | Replaces (repo) | Feeds |
|---|---|---|
| B1_cell_counts.py | *(no script; the repo ships STab2_*.csv)* | Supp Table 2 → `Pct_stats_new.R` (Fig 1G-I, S1E-F, S4A), `Correlations_and_clustering.R` (Fig 2A, S4B-C), `Cell_count_SFig1_plot.R` |
| B2_abundances.py | `02_celltype_abundances/*` | Within-group abundances, Tumour vs H/B Mann-Whitney |
| B3_gene_pct.py | `09_small_issues/ComputeCellProportion/*` | The ≥30%-expressed filters in the DEA R scripts |
| B4_pseudobulk_dea.py | `05_DEA/5_Pseudobulk_DE_Analysis.ipynb` | `DEA_TvsBH.R` (Fig 4D, 5B-C), `DEA_LUAD_vs_LUSC.R`, `DEA_Intratumour.R` (Fig 5I-J), `Downsampling_iteration.R` (Fig S6) |
| B5_cellphonedb.py | `04_cell2cell_interaction/CellPhoneDB/*` | `cellphoneDB_data_and_figures.R` (Fig 2B-C, E-F, S4D, S5G) |
| ported/B6* | `03_label_transfer_analysis/*` | scArches label-transfer check |
| ported/B7* | `06_trajectory_analysis/*` | PAGA + force-directed layouts |
| ported/B8* | `08_combined_foetal_analysis/*` | Onco-foetal comparison (needs the foetal atlas) |
| ported/B9* | `LRdotplots/*`, `09_small_issues/CheckCAMLs/a1,a2` | Fig 2D, S4E-F, 1E-F, S1D |
| R/*.R | `R_pipeline/*.R`, `CheckCAMLs/e2_DESeq2_on_pseudo.R` | Paths only; logic unchanged |

**Built-in checks against the authors' outputs.** B1 and B3 compare your tables with the copies shipped in the repo
(`metadata/repo_reference_tables/`), giving `STab2_check.csv` and printed max differences. Identical numbers
mean your annotated objects and filters match the authors'.

## Problems found in the original code

1. **The Harmony script's regression never takes effect.** `run_hvg_pca_harmony.py` runs `regress_out(total_counts, n_genes)`, then sets `X` back to the pre-regression scaled layer before PCA. A2 reproduces what was actually saved, with no regression.
2. **Scrublet runs once on all samples merged.** Doublet rates and simulated doublets are meant to be per sample. The original behaviour is the default; set `SCRUBLET_PER_SAMPLE = True` for the standard approach.
3. **The per-sample gene filter happens before the outer merge.** A gene seen in fewer than 10 cells of one sample is zeroed in that sample, even if the gene is common elsewhere. This is kept, to reproduce the authors' objects.
4. **The pseudobulk DEA isn't reproducible.** It uses `random.randrange` with no seed across 101 subsampling iterations, so reruns never match. B4 is seeded.
5. **The DEA design has two problems.**
   - It adds a pseudocount of 1 before DESeq2 (kept). DESeq2 normally takes raw integer counts.
   - The LUAD vs LUSC comparison has no code in the repo. With `~ Condition + patient`, each patient sits in only one group, so the design is rank-deficient. B4 drops the patient term when it would be inestimable.
6. **The Tumour vs Background DEA isn't against healthy tissue.** The R script calls it "TvsBH", but the notebook excludes Patient 1, Patient 4 and all donors, so the comparison is tumour vs background.
7. **The CellPhoneDB input scripts crash.** `data_creation.py` reads `lung_config["Cancer_type"]`, which `config.py` doesn't define. `run_data_creation.py` passes `--stratified`, which the parser doesn't accept. B5 uses the LUAD/LUSC patient lists from the other scripts.
8. **Missing step:** no script turns CellPhoneDB output into the `*_filtered_pairs.csv` files the R script reads. B5 `collect` builds them from `significant_means` (p < 0.05). **This is a reconstruction.**
9. **`calculate_abundances.py` divides by zero** for a patient with no cells of a broad group, and its JSON drops the patient labels. Both are fixed in B2.
10. **Missing inputs for Fig 6:** `Foetal_macs_signature.R` reads `Fetal_Macs/C2filtered.h5ad`, which no script produces, and MoMac-VERSE (`MOMAC_RDS`), an external download. Fig 6B/D/F/G can't be reproduced from the repo alone.
11. **Old GPU flags.** The label-transfer script used `use_gpu=True`, which current scvi-tools/scArches reject. It's removed in the port.
12. **Foetal atlas columns may not match.** B8a expects the foetal object's obs columns `batch` / `new_celltype` and var `gene_symbols`. A cellxgene download names these differently (e.g. `cell_type`, `feature_name`), so rename them after download.

**Not ported:** notebooks that are exploratory or only for the revision. These are `03/b2_label_transfer_analyse.all.ipynb`, `09/CheckCAMLs/b_check_doublets.ipynb`, `09/CheckCAMLs/e1_subclustering_CAMLs_and_pseudobulking.ipynb` (input to `e2_DESeq2_on_pseudo.R`), `09/ReplotUMAPs` and `09/STAB1_percentage`. Run them directly after changing their `Data/...` paths. CopyKAT (`07`) lives in a separate repo: https://github.com/sdentro/copykat_pipeline.

## Environments

The original used several conda environments (`scRNA-Seq/Requirements/conda_environments/`). Roughly:
- **Main** (A1–A3, B1–B4, B9): Python 3.10, scanpy, anndata, harmonypy, scrublet, leidenalg, pydeseq2, openpyxl, statsmodels.
- **CellPhoneDB**: v5 (`pip install cellphonedb`) works with B5's `run` step. To match the paper exactly, use v2.1.x (Python 3.7) and its CLI with the printed commands. v2 needs a genes × cells text matrix: `sc.read_h5ad(...).to_df().T.to_csv(..., sep="\t")`.
- **scArches** (B6b), **pegasus + scvelo** (B7b-c, B8): separate environments, as in the original.
- **R 4.x**: tidyverse, pheatmap, corrplot, ComplexHeatmap, circlize, ggalluvial, ggsankey, Vennerable, ggvenn, EnhancedVolcano, clusterProfiler, Homo.sapiens, DESeq2, DropletUtils, Seurat + SeuratDisk (Fig 6).

## Verification status

**Tested** on synthetic data (14 samples, real cell-type names, E-MTAB-13526-style file naming):
- A1 → A3: matching recovered 89% of cells by barcode, with ARI 0.85–0.92.
- B1–B4, B5 `prepare` and `collect`.

**Not tested:**
- B5 `run`
- the ported B6–B9 scripts (only path edits)
- the R scripts (only path edits)
- B4's `--engine rpy2`

**Before the full DEA,** run B4 with `--iterations 5 --only "AT2 cells"` once to check timing.
