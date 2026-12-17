"""
Configuration for the scRNA-seq half (E-MTAB-13526). Edit paths here only.

Route A (rebuild): per-sample matrices -> QC -> Harmony -> Leiden -> match published labels.
Route B (figures): analyses in the paper, run from the deposited annotated objects.
"""
from pathlib import Path

PROJECT = Path("~/Documents/sc_spacial_nsclc/sc_spacial_nsclc-clone").expanduser()

SC_RAW_DIR = PROJECT / "scrna_data"          # E-MTAB-13526 *-matrix.mtx.gz / *-barcodes.tsv.gz / *-features.tsv.gz
SC_OUT = PROJECT / "results" / "scrna"       # all scRNA outputs
# Results tree mirrors the folder names the authors' R scripts expect (DEA/..., CellPhoneDB/..., _FIGURES/...),
# so the ported R scripts in scrna/R/ only need RES pointed here.
RES = SC_OUT

ANNOTATED = {
    "Tumour": PROJECT / "reference" / "10X_Lung_Tumour_Annotated_v2.h5ad",
    "Healthy_Background": PROJECT / "reference" / "10X_Lung_Healthy_Background_Annotated_v2.h5ad",
}
LABEL_COL = {"Tumour": "Cell types v25", "Healthy_Background": "Cell types v12"}
REMOVE = {
    "Tumour": ["Cycling myeloid cells,2,0 (to remove)", "Mast cells,3 (to remove)", "Mast cells,9 (to remove)"],
    "Healthy_Background": ["Mast cells,7 (to remove)", "Mast cells,9 (to remove)", "8,1"],
}

# External datasets (Route B, steps B7-B8 / R Foetal_macs_signature.R)
FOETAL_H5AD = PROJECT / "external" / "foetal_lung_he2022.h5ad"   # cellxgene collection 2d2e2acd-dade-489f-a2da-6c11aa654028
MOMAC_RDS = PROJECT / "external" / "2021_MoMac_VERSE.RDS"

SEED = 0

# ------------------------------------------------------------------ Route A parameters (original values)
LOADER = dict(min_genes=10, min_cells=10, min_genes_gt1=10)      # scRNA_functions.load10XSanger
QC = dict(min_genes=180, max_genes=6000, min_counts=400, max_counts=100_000, max_pct_mt=20, gene_min_cells=10)
SCRUBLET = dict(expected_doublet_rate=0.06, min_counts=2, min_cells=3, min_gene_variability_pctl=85, n_prin_comps=30)
SCRUBLET_PER_SAMPLE = False      # original: one Scrublet run on all samples merged. True = per sample (recommended practice)
EXCLUDE_PATIENTS_A = ["Donor 3"]  # "suspected adenocarcinoma" (run_hvg_pca_harmony.py)
HVG = dict(min_mean=0.00125, max_mean=3, min_disp=0.5)
N_PCS = 15
HARMONY_KEYS = ["batch"]          # the saved objects were harmonised on batch (= patient_sample) only
LEIDEN_RESOLUTION = 1.0
RAW_BARCODE_WARN = 50_000         # more barcodes than this in one sample -> matrix is unfiltered; run A0 EmptyDrops

# ------------------------------------------------------------------ Route B cohort definitions (from the repo)
LUAD = ["Patient 5", "Patient 6", "Patient 7", "Patient 9", "Patient 10", "Patient 13", "Patient 14", "Patient 15",
        "Patient 16", "Patient 21", "Patient 22", "Patient 24", "Patient 25"]
LUSC = ["Patient 2", "Patient 3", "Patient 4", "Patient 8", "Patient 11", "Patient 18", "Patient 19", "Patient 20"]
DEA_EXCLUDE = ["Patient 1", "Patient 4", "Donor 1", "Donor 2", "Donor 3"]   # 5_Pseudobulk_DE_Analysis.ipynb
DEA_ITER = 101

# Broad groups (02_celltype_abundances/calculate_abundances.py; union of the Tumour and H/B dictionaries)
BROAD = {
    "Cycling T cells": "T cells", "Cycling cytotoxic T cells": "T cells", "Cytotoxic T cells": "T cells",
    "Exhausted cytotoxic T cells": "T cells", "Cycling exhausted cytotoxic T cells": "T cells",
    "Downregulated T cells": "T cells", "Naive T cells": "T cells", "Tregs": "T cells", "Exhausted T cells": "T cells",
    "Gamma delta T cells": "T cells",
    "B cells": "B cells", "Downregulated B cells": "B cells", "TNF+ B cells": "B cells", "LYZ+ B cells": "B cells",
    "Plasma B cells": "B cells", "Cycling plasma B cells": "B cells", "Immature plasma B cells": "B cells",
    "NKB cells": "B cells",
    "Cycling anti-inflammatory macrophages": "Anti-inflammatory macrophages",
    "STAB1+ anti-inflammatory macrophages": "Anti-inflammatory macrophages",
    "Anti-inflammatory macrophages": "Anti-inflammatory macrophages",
    "Anti-inflammatory alveolar macrophages": "Anti-inflammatory macrophages",
    "Cycling anti-inflammatory alveolar macrophages": "Anti-inflammatory macrophages",
    "Pro-inflammatory macrophages": "Pro-inflammatory macrophages",
    "Immature myeloid cells": "Immature myeloid cells", "Odd immature cells": "Immature myeloid cells",
    "mo-DC2": "DCs", "Cycling mo-DC2": "DCs", "cDC2": "DCs", "Cycling cDC2": "DCs", "pDCs": "DCs",
    "Mast cells": "Mast cells", "Cycling mast cells": "Mast cells",
    "CAMLs": "CAMLs",
    "NK cells (higher cytotoxicity)": "NK cells", "NK cells (lower cytotoxicity)": "NK cells",
    "AT2 cells": "Stroma", "Cycling AT2 cells": "Stroma", "Ciliated epithelial cells": "Stroma",
    "Activated adventitial fibroblasts": "Stroma", "Lymphatic endothelial cells": "Stroma", "Fibroblasts": "Stroma",
    "Cycling epithelial cells": "Stroma", "Atypical epithelial cells": "Stroma",
    "Transitioning epithelial cells": "Stroma", "Club cells": "Stroma",
}

# Pseudobulk DEA comparisons, with the file stems the authors' R scripts read
DEA_DIR = "DEA/DEG_pseudobulk_Manos/Downsampling_1"
DEA_TVSBH = {   # Tumour vs Background (H/B object minus donors); log2FC > 0 = tumour
    "Activated adventitial fibroblasts": "Activated_adventitial_fibroblasts",
    "Anti-inflammatory alveolar macrophages": "Antiinflammatory_alveolar_macrophages",
    "Anti-inflammatory macrophages": "Antiinflammatory_macrophages",
    "AT2 cells": "AT2_cells",
    "B cells": "Bcells",
    "Cytotoxic T cells": "CytotoxicTcells",
    "Exhausted cytotoxic T cells": "ExhaustedCytotoxicTcells",
    "Immature myeloid cells": "Immaturemyeloidcells",
    "Lymphatic endothelial cells": "Lymphatic_endothelial_cells",
    "NK cells (higher cytotoxicity)": "NKcellshighercytotoxicity",
    "NK cells (lower cytotoxicity)": "NKcellslowercytotoxicity",
    "Naive T cells": "NaiveTcells",
    "Plasma B cells": "PlasmaBcells",
    "Pro-inflammatory macrophages": "Proinflammatory_macrophages",
    "mo-DC2": "moDC2",
}
DEA_LUAD_LUSC = {   # within tumour; log2FC > 0 = LUSC
    "Anti-inflammatory alveolar macrophages": "AntiInflammatoryAlveolarMacrophages",
    "Anti-inflammatory macrophages": "AntiInflammatoryMacrophages",
    "CAMLs": "CAMLs",
    "STAB1+ anti-inflammatory macrophages": "STAB1pos_AntiInflammatoryMacrophages",
}
INTRA = {"AIM": "Anti-inflammatory macrophages", "AlveolarM": "Anti-inflammatory alveolar macrophages",
         "STAB1": "STAB1+ anti-inflammatory macrophages", "CAMLs": "CAMLs"}
DEA_INTRATUMOUR = [("AIM", "STAB1"), ("AlveolarM", "AIM"), ("AlveolarM", "STAB1")]   # log2FC > 0 = first
DEA_ITERATION_XLSX = ("CAMLs", "STAB1")   # Downsampling_iteration.R reads per-iteration sheets for this pair

# CellPhoneDB (04_cell2cell_interaction)
CPDB = dict(subsample_fraction=0.5, threshold=0.3, iterations=1000, seed=42)
CPDB_DIR = "CellPhoneDB/NONintegrated_220901"


def out(*parts):
    p = RES.joinpath(*parts)
    p.parent.mkdir(parents=True, exist_ok=True)
    return p
