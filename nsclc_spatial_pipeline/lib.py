"""Shared helpers (replaces visium_qc_and_visualisation.read_and_qc and _functions.py)."""
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

import config as C


def sample_sheet():
    path = C.OUT_DIR / "sample_sheet.csv"
    if not path.exists():
        sys.exit(f"Missing {path}. Run 00_prepare_visium.py first.")
    return pd.read_csv(path)


def read_section(sample):
    """Read one Space Ranger section laid out by 00_prepare_visium.py."""
    a = sc.read_visium(C.VISIUM_DIR / sample, count_file="filtered_feature_bc_matrix.h5", load_images=True)
    a.var_names_make_unique()
    a.obs["sample"] = sample
    a.var["SYMBOL"] = a.var_names.astype(str)
    a.var["ENSEMBL"] = a.var["gene_ids"].astype(str)
    a.var_names = a.var["ENSEMBL"]
    # raw UMI total before any gene filtering (for QC_UMI_BASIS = "all_genes")
    a.obs["total_counts_all_genes"] = np.asarray(a.X.sum(1)).ravel()
    # Key the image dict by our sample ID. The original select_slide() looked the key up by
    # substring of the Space Ranger ID, which breaks once sections are renamed.
    a.uns["spatial"] = {sample: next(iter(a.uns["spatial"].values()))}
    a.obs_names = sample + "_" + a.obs_names.astype(str)
    a.obs.index.name = "spot_id"
    return a


def read_environment(env):
    sheet = sample_sheet()
    samples = sheet.loc[sheet["environment"] == env, "sample"].tolist()
    if not samples:
        sys.exit(f"No sections for environment {env}")
    slides = [read_section(s) for s in samples]
    adata = ad.concat(slides, join="inner", merge="same", uns_merge="unique")
    adata.var = slides[0].var.loc[adata.var_names].copy()
    return adata


def select_slide(adata, s, s_col="sample"):
    slide = adata[adata.obs[s_col] == s].copy()
    slide.uns["spatial"] = {s: adata.uns["spatial"][s]}
    return slide


def abundance_table(adata, field=C.ABD_FIELD):
    """cell2location abundance as a spots x cell-type DataFrame with clean column names."""
    df = adata.obsm[field].copy()
    prefix = field.replace("_cell", "cell") + "_"
    df.columns = [c[len(prefix):] if c.startswith(prefix) else c for c in df.columns]
    return df


def assert_counts(X, what):
    sub = X[:1000]
    vals = sub.data if hasattr(sub, "data") else np.asarray(sub).ravel()
    if vals.size and not np.allclose(vals, np.round(vals)):
        sys.exit(f"{what}: .X does not look like raw integer counts; cell2location needs raw counts.")
