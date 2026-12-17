# NSCLC pipeline: a clean reproduction of cvejic-group/lung

- **Spatial (this file):** `SpatialTranscriptomics/`, E-MTAB-13530.
- **Single-cell:** see [`scrna/README.md`](scrna/README.md), E-MTAB-13526.

Both halves read the two annotated objects from the same `reference/` folder.
If you rebuild them with scRNA Route A, `scrna/A3_cluster_and_match.py` writes
`*_rebuilt_annotated.h5ad`, which can also serve as the cell2location reference.

Paper: De Zuani, Xue, Park et al., *Single-cell and spatial transcriptomics analysis of non-small cell lung cancer*,
Nat Commun 15, 4388 (2024). Data: E-MTAB-13530 (Visium, which you have) and E-MTAB-13526 (scRNA-seq).

## What the repo actually is

The repo holds **two pipelines**. The spatial one depends on the scRNA-seq one:

```
scRNA-Seq/  (E-MTAB-13526)                               SpatialTranscriptomics/  (E-MTAB-13530)
 0 EmptyDrops -> 1 merge+QC -> 2 Harmony -> 3 clustering
   + manual annotation rounds ("Cell types v25" tumour,
     "Cell types v12" healthy/background)
   = 10X_Lung_Tumour_Annotated_v2.h5ad  ─────────────┐
   = 10X_Lung_Healthy_Background_Annotated_v2.h5ad ──┤
                                                     ▼
                                   cell2location: reference regression -> map Visium -> q05 abundances
                                                     ▼
                                   spot QC (>=800 UMI) -> composition (Fig 3A-B, 4C/G)
                                                      -> co-location dendrogram + NMF (Fig 4H-I)
                                                      -> L-R co-localisation + chi2 (Fig 3C-E)
```

`Metadata/spatial_metadata.csv` is only the section list for the spatial half: 8 patients, 20 tumour
and 16 background sections, plus 4 healthy-donor sections. Your 40 downloaded sections match it exactly.

## Prerequisite: the annotated scRNA-seq reference (E-MTAB-13526)

cell2location needs the two annotated scRNA-seq objects, with raw counts and the obs columns
`Cell types v25` / `Cell types v12`, `patient_sample` and `environment`. The code cannot regenerate the
labels, because they came from manual subclustering rounds. The authors deposited the finished objects as
"Additional Files" on E-MTAB-13526, so **download just these two**:

- `10X_Lung_Tumour_Annotated_v2.h5ad`
- `10X_Lung_Healthy_Background_Annotated_v2.h5ad`

You don't need the per-sample `*-matrix.mtx.gz` / `barcodes` / `features` files or the FASTQs (ENA ERP153272).
Those are only for rerunning `scRNA-Seq/PythonPipeline/01_preprocessing_annotation`, which the spatial figures don't need.

Put them in `reference/` (or change `config.SC_REFERENCE`), then run `python check_reference.py`. It checks
the files hold raw integer counts, have the obs columns step 01 uses, and contain the labels the config removes.
If counts sit in `.raw` or a layer rather than `.X`, or a column name differs, change step 01 or `config.py` to match.

## Running it

```bash
conda env create -f environment.yml && conda activate nsclc-spatial
# edit config.py: PROJECT, SC_REFERENCE
bash run_all.sh          # or step by step:
python 00_prepare_visium.py
python 01_reference_signatures.py -e Tumour    # x3 environments, GPU
python 02_map_cell2location.py   -e Tumour     # x3 environments, GPU (3000 epochs)
python 03_spot_qc.py --plots
python 04_celltype_frequency.py
python 05_colocalisation.py
python 06_lr_colocalisation.py
python 07_lr_tests.py
python 08_lr_spatial_plots.py
Rscript R/09_abundance_figures.R  results/downstream_filtered800_q05 results/sample_sheet.csv
Rscript R/10_lr_heatmap_boxplot.R results/downstream_filtered800_q05/LRres
```

| Step | Replaces (repo) | Output → figure |
|---|---|---|
| 00_prepare_visium | the hard-coded Space Ranger ID lists in `config.py`, `Spatial_metadata.csv` | `visium/<ID>/`, `sample_sheet.csv` |
| 01_reference_signatures | `cell2location/estimate_expression_signatures.py` | per-cell-type signatures |
| 02_map_cell2location | `cell2location/run_cell2location.py` | `sp.h5ad` with q05 abundances |
| 03_spot_qc | `downstream_analysis/a1_spatial_qc.py` | `<env>_sp_cleaned.h5ad`, QC summary |
| 04_celltype_frequency | `b1_summarise_frequency.py` | `cell_type_frequencies.csv` |
| 05_colocalisation | `b3_retrieve_colocalisation.py`, `b4_NMF_colocation.py` | Fig 4H-I |
| 06_lr_colocalisation | `c1_LR_colocalisation.py` | spot counts, MCC, % co-localising |
| 07_lr_tests | `c3_LR_colocalisation_test.py` | chi2 tumour vs background per patient |
| 08_lr_spatial_plots | `c2_LR_colocalisation_plot.py` | Fig 3E |
| R/09_abundance_figures | `b2_Spatial_R_filtered.R` | Fig 3B bars + Wilcoxon stats |
| R/10_lr_heatmap_boxplot | `c4_LR_heatmap_and_boxplot.R` | Fig 3C-D |

Parameters are the same as the original code: N_cells_per_location 8, detection_alpha 200, 3000 epochs,
q05 abundance, a 800-UMI spot filter, NMF n_fact 7-10, and Bonferroni ×309×8 with ≥4 patients for the heatmap.

**Not needed for the figures:** `cell2location/run_cell_abundances.py`, `run_colocation*.py`, `spatial_autocorrelation_pysal.py`,
`LR_construct_null.py`, `cell_type_LR_*`, `plot_CCI_vs_cell_proportion.py`, `study_threshold_LR.py`.
The cell2location README calls these "under development". `Visium_scRNA_comparison.R` is a supplementary comparison that reads files from the authors' desktop.

## Problems found in the original code (and what this version does)

1. **Sample names.** The repo identifies sections by Space Ranger IDs (`spaceranger110_count_..._LNGsp9476038_...`); ArrayExpress names them `P10_T1`. Step 00 derives patient, tissue and histology from the ArrayExpress name. If the SDRF links them, it also adds the Space Ranger ID, so you can compare against the repo's shipped `cell_type_frequencies.csv` and `LRcolocalisation_Chi2_TvsB.csv`.
2. **`select_slide()` finds images by substring of the Space Ranger ID.** That breaks after renaming. Images are now keyed by the sample ID.
3. **Path mismatch:** `a1` writes to `STx_results_filtered800_q05/`, but `c1`–`c3` read from `STx_results_800/`. Everything now goes through one `downstream_dir()`.
4. **Missing input:** `c4` reads `LRcolocalisation_SpotPercentage_TvsB.csv`, but no script creates it. `06` now builds it from the spot counts (100 × co-localising spots / all spots, per patient × tissue). **This is my reconstruction.** Compare it with the copy shipped in the repo before relying on it.
5. **`c2` skipped Patient 17** (label `NSCLC`), because it only looped over LUAD/LUSC/Healthy/Background. All labels are plotted now.
6. **`c1` would crash** if an L-R gene had been dropped when Visium genes were intersected with the reference. Missing genes now trigger a warning and their pairs are skipped.
7. **The 800-UMI filter counts UMIs after MT genes are removed and after intersecting with the reference genes.** The paper says "total UMI". The original behaviour is the default (`QC_UMI_BASIS="mapped_genes"`); set it to `"all_genes"` to filter on raw totals.
8. **Statistics to be aware of (left unchanged):**
   - `b1`'s Mann-Whitney compares Healthy vs Background, not Tumour.
   - `c4` corrects for 309 × 8 tests, but only 24 pairs are tested here (`c3` itself corrects for 24 × 8).
   - `c1` binarises raw gene UMIs (count > section median). For sparse genes the median is 0, so "present" effectively means "any count". The paper's text says "abundance".
9. **Old APIs.** The repo used `scvi.data.setup_anndata(...)` and `use_gpu=True` from before scvi-tools 1.0. The new code uses `Model.setup_anndata` and leaves the device to auto-detection.
10. **Metadata typos (left as is, unused).** `downstream_analysis/Spatial_metadata.csv` has spreadsheet auto-fill damage: Age goes 72, 73, 74… and Stage goes M0, M1, M2… within the same patient. Don't use its Age or Stage columns.
11. `b3` colours liver cell types (`Hepatocytes`, `LSECs`…), left over from another project. Removed.

## Verification status

- **Tested:** steps 00 and 03–08 ran end to end on a synthetic 40-section dataset with your exact file naming and archive layout. This covered tar unpacking, `read_visium`, the multi-section merge, QC, frequencies, dendrograms, L-R statistics and the spatial plots.
- **Not tested:**
  - Steps 01–02, which need cell2location, a GPU and the reference.
  - NMF (`05` without `--skip-nmf`).
  - The two R scripts, which are path-only edits of the originals.
- **Sanity check:** after step 03 you should have 20 Tumour, 16 Background and 4 Healthy sections. Compare your `cell_type_frequencies.csv` with the repo's copy in `downstream_analysis/`, which has 37, 33 and 27 cell types for Tumour, Background and Healthy.
