#!/usr/bin/env bash
# scRNA-seq half. Run from this folder. Comment out what you don't need.
set -euo pipefail
cd "$(dirname "$0")"
export SC_RES=$(python -c "import sc_config as C; print(C.RES)")
export SC_META=metadata

# ---------- Route A: rebuild from per-sample matrices (optional; hours, ~100+ GB RAM for all samples)
# Rscript A0_emptydrops.R <scrna_data> <scrna_data_emptydrops>   # only if A1 says the matrices are unfiltered
python A1_merge_qc.py
python A2_batch_correct.py --env Tumour
python A2_batch_correct.py --env Healthy_Background
python A3_cluster_and_match.py --env Tumour
python A3_cluster_and_match.py --env Healthy_Background

# ---------- Route B: paper analyses from the deposited annotated objects
python B1_cell_counts.py                         # Supp Table 2 -> Fig 1, 2A
python B2_abundances.py                          # within-group abundances + Mann-Whitney
python B3_gene_pct.py                            # % cells expressing, used to filter DEGs
python B4_pseudobulk_dea.py --set tvsbh          # long: 101 iterations x 15 cell types
python B4_pseudobulk_dea.py --set luad_lusc
python B4_pseudobulk_dea.py --set intratumour
python B5_cellphonedb.py prepare
python B5_cellphonedb.py run --db cellphonedb.zip   # or run the printed v2 commands in a CellPhoneDB v2 env
python B5_cellphonedb.py collect

# Ported figure scripts (separate envs: scArches / pegasus+scvelo; see README)
python ported/B6a_label_transfer_select_hvgs.py && python ported/B6b_label_transfer_scarches.py
python ported/B7a_trajectory_paga.py && python ported/B7b_trajectory_fle_pegasus.py && python ported/B7c_trajectory_plot.py
python ported/B8a_foetal_combine.py && python ported/B8b_foetal_pegasus.py
python ported/B9a_LR_dotplots_shared.py && python ported/B9b_LR_dotplots_specific.py
python ported/B9c_check_CAMLs_contour_violin.py && python ported/B9d_check_CAMLs_subclusters.py

# R figures (paths come from SC_RES / SC_META)
for f in Plot_clinical Pct_stats_new Cell_count_SFig1_plot Correlations_and_clustering \
         cellphoneDB_data_and_figures DEA_TvsBH DEA_LUAD_vs_LUSC DEA_Intratumour Downsampling_iteration; do
  Rscript "R/$f.R"
done
# Rscript R/Foetal_macs_signature.R   # needs Fetal_Macs/C2filtered.h5ad (not produced by any repo script) + MOMAC_RDS
