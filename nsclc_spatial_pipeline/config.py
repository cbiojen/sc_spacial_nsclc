"""
Central configuration for the NSCLC Visium (E-MTAB-13530) reproduction pipeline.

Edit the paths in this one file. Every script imports from here, which replaces the
dozens of hard-coded /lustre and /nfs paths in the original cvejic-group/lung repo.
"""
from pathlib import Path

# ---------------------------------------------------------------- paths
PROJECT = Path("~/Documents/sc_spacial_nsclc/sc_spacial_nsclc-clone").expanduser()

RAW_DIR = PROJECT / "data"                  # the E-MTAB-13530 downloads (*.h5, *-spatial.tar)
VISIUM_DIR = PROJECT / "visium"             # step 00 writes one Space Ranger-style folder per section here
OUT_DIR = PROJECT / "results"               # all outputs

# Annotated scRNA-seq reference objects (E-MTAB-13526 / authors). Raw counts must be in .X.
# These are the outputs of scRNA-Seq/PythonPipeline/01_preprocessing_annotation in the repo.
SC_REFERENCE = {
    "Tumour": PROJECT / "reference" / "10X_Lung_Tumour_Annotated_v2.h5ad",
    "Healthy_Background": PROJECT / "reference" / "10X_Lung_Healthy_Background_Annotated_v2.h5ad",
}

SDRF = RAW_DIR / "E-MTAB-13530.sdrf.txt"    # optional: used only to map P10_T1-style IDs to Space Ranger IDs

# ---------------------------------------------------------------- cohort
# Histology per patient (from Metadata/spatial_metadata.csv in the repo)
PATIENT_LABEL = {
    "P10": "LUAD", "P11": "LUSC", "P15": "LUAD", "P16": "LUAD",
    "P17": "NSCLC", "P19": "LUSC", "P24": "LUAD", "P25": "LUAD",
}
ENVIRONMENTS = ["Healthy", "Background", "Tumour"]

# ---------------------------------------------------------------- scRNA reference (cell2location step a)
REFERENCE = {
    "Tumour": {
        "file": "Tumour",
        "label_col": "Cell types v25",
        "remove": ["Cycling myeloid cells,2,0 (to remove)", "Mast cells,3 (to remove)", "Mast cells,9 (to remove)"],
        "epochs": 100,
    },
    "Healthy": {
        "file": "Healthy_Background",
        "label_col": "Cell types v12",
        "remove": ["Mast cells,7 (to remove)", "Mast cells,9 (to remove)", "8,1"],
        "epochs": 500,   # original code: 500 for Healthy, 100 otherwise
    },
    "Background": {
        "file": "Healthy_Background",
        "label_col": "Cell types v12",
        "remove": ["Mast cells,7 (to remove)", "Mast cells,9 (to remove)", "8,1"],
        "epochs": 100,
    },
}
SC_BATCH_KEY = "patient_sample"      # obs column in the reference objects
SC_ENV_KEY = "environment"           # obs column: Healthy / Background (Healthy_Background object)

# ---------------------------------------------------------------- cell2location (step b)
C2L = dict(
    N_cells_per_location=8,
    detection_alpha=200,
    max_epochs=3000,
    batch_size=2500,
    num_posterior_samples=1000,
)
SEED = 42

# ---------------------------------------------------------------- downstream
ABD_FIELD = "q05_cell_abundance_w_sf"   # 5% posterior quantile, as in the paper
GENE_COUNT_THRESH = 800                 # spots kept if UMI sum >= 800
# The original code computes the UMI sum AFTER MT genes were dropped and genes were
# intersected with the scRNA reference ("mapped_genes"). The paper text says "total UMI".
# Keep "mapped_genes" to reproduce the published numbers; "all_genes" uses the full matrix.
QC_UMI_BASIS = "mapped_genes"

NMF_N_FACT = list(range(7, 11))         # b4_NMF_colocation.py
NMF_RESTARTS = 5

LR_PAIRS = [
    ("CTLA4", "CD86"), ("LGALS9", "HAVCR2"), ("NECTIN2", "TIGIT"),
    ("NECTIN2", "CD226"), ("CD96", "NECTIN1"), ("PDCD1", "CD274"),
    ("HLA-F", "LILRB1"), ("HLA-F", "LILRB2"), ("FLT1", "VEGFA"),
    ("FLT1", "VEGFB"), ("KDR", "VEGFA"), ("NRP1", "VEGFA"),
    ("NRP1", "VEGFB"), ("NRP2", "VEGFA"), ("EGFR", "EREG"),
    ("EGFR", "AREG"), ("EGFR", "HBEGF"), ("EGFR", "MIF"),
    ("CD40", "CD40LG"), ("CD2", "CD58"), ("CD28", "CD86"),
    ("CCL21", "CCR7"), ("TNFRSF13B", "TNFSF13B"), ("TNFRSF13C", "TNFSF13B"),
]
# Bonferroni factor used for the Fig. 3C heatmap (paper: 309 L-R pairs x 8 patients)
LR_BONFERRONI_N = 309 * 8
LR_MIN_PATIENTS = 4


def env_dir(env):
    d = OUT_DIR / "cell2location" / env
    d.mkdir(parents=True, exist_ok=True)
    return d


def downstream_dir():
    d = OUT_DIR / f"downstream_filtered{GENE_COUNT_THRESH}_q05"
    d.mkdir(parents=True, exist_ok=True)
    return d
