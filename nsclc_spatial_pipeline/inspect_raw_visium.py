"""
A first look at the raw Visium data, from a modelling point of view. Needs only step 00.

    python inspect_raw_visium.py                 # all sections
    python inspect_raw_visium.py --samples P10_T1 P10_B1 D1_1

Prints to the terminal:
  * what is inside one raw .h5 file and one positions file (as stored on disk)
  * per section: spots, genes, sparsity, counts per spot, genes per spot
  * the distribution of count values (how many 0s, 1s, 2s, ...)
  * the most-counted genes overall

Writes to results/raw_look/:
  spots.csv            one row per spot: ids, labels, grid + pixel position, QC numbers   (pandas-ready)
  genes.csv            one row per gene: symbol, Ensembl id, total counts, % spots detected
  all_sections.h5ad    every section stacked into one AnnData (raw counts, sparse), with spots.csv as .obs
  plots.pdf            histograms: UMIs/spot, genes/spot, count values, gene detection rate, mean vs variance
"""
import argparse
import warnings

warnings.filterwarnings("ignore", message="Variable names are not unique")
warnings.filterwarnings("ignore", category=FutureWarning)   # scanpy's read_visium deprecation notice

import anndata as ad
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.backends.backend_pdf as mpdf
import numpy as np
import pandas as pd
import scipy.sparse as sp

import config as C
from lib import sample_sheet, read_section


def show_raw_files(sample):
    d = C.VISIUM_DIR / sample
    print(f"\n================ raw files for {sample} ================")
    print(f"\n{d / 'filtered_feature_bc_matrix.h5'}  (HDF5, the 10x layout)")
    with h5py.File(d / "filtered_feature_bc_matrix.h5", "r") as f:
        def walk(name, obj):
            if isinstance(obj, h5py.Dataset):
                print(f"  {name:<28} shape={obj.shape!s:<14} dtype={obj.dtype}")
        f.visititems(walk)
        m = f["matrix"]
        n_genes, n_spots = m["shape"][:]
        print(f"  -> matrix is genes x spots = {n_genes} x {n_spots}, stored sparse (CSC):")
        print(f"     data    = the non-zero counts ({m['data'].shape[0]:,} of them)")
        print(f"     indices = gene row of each count;  indptr = where each spot's counts start")
        print(f"  first 3 barcodes: {[b.decode() for b in m['barcodes'][:3]]}")
        print(f"  first 3 genes:    {[g.decode() for g in m['features']['name'][:3]]}")

    pos = sorted((d / "spatial").glob("tissue_positions*.csv"))[0]
    has_header = pos.read_text().splitlines()[0].startswith("barcode")
    cols = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
    t = pd.read_csv(pos, header=0 if has_header else None, names=None if has_header else cols)
    print(f"\n{pos}  (one row per spot on the slide, {len(t)} rows, {int(t['in_tissue'].sum())} under tissue)")
    print(t.head(3).to_string(index=False))
    print(f"\n{d / 'spatial' / 'scalefactors_json.json'}")
    print("  " + (d / "spatial" / "scalefactors_json.json").read_text().strip())


def main(samples):
    sheet = sample_sheet().set_index("sample")
    samples = samples or sheet.index.tolist()
    out = C.OUT_DIR / "raw_look"
    out.mkdir(parents=True, exist_ok=True)

    show_raw_files(samples[0])

    slides = []
    for s in samples:
        a = read_section(s)
        a.var_names = a.var["SYMBOL"].values
        a.var_names_make_unique()
        slides.append(a)
    adata = ad.concat(slides, join="inner", merge="same", uns_merge="unique")
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)

    obs = adata.obs.copy()
    obs["total_counts"] = np.asarray(X.sum(1)).ravel()
    obs["n_genes"] = np.asarray((X > 0).sum(1)).ravel()
    mt = adata.var_names.str.startswith("MT-")
    obs["pct_MT"] = 100 * np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(obs["total_counts"], 1)
    obs[["pxl_x", "pxl_y"]] = adata.obsm["spatial"]
    for c in ["Patient_number", "environment", "Label", "Broad_type"]:
        obs[c] = sheet.loc[obs["sample"], c].values
    obs = obs[["sample", "Patient_number", "environment", "Label", "Broad_type", "array_row", "array_col",
               "pxl_x", "pxl_y", "total_counts", "n_genes", "pct_MT"]]
    adata.obs = obs

    # ---------------------------------------------------------------- terminal summary
    print("\n================ the combined matrix ================")
    print(f"spots x genes = {X.shape[0]:,} x {X.shape[1]:,}   ({len(samples)} sections)")
    print(f"non-zero entries: {X.nnz:,} = {100 * X.nnz / (X.shape[0] * X.shape[1]):.2f}% of the matrix "
          f"(the rest are 0)")
    print(f"dense float32 size would be {X.shape[0] * X.shape[1] * 4 / 1e9:.1f} GB; "
          f"sparse it is {(X.data.nbytes + X.indices.nbytes + X.indptr.nbytes) / 1e9:.2f} GB")

    print("\nper section:")
    per = obs.groupby("sample").agg(
        environment=("environment", "first"), spots=("total_counts", "size"),
        median_UMIs=("total_counts", "median"), median_genes=("n_genes", "median"),
        median_pct_MT=("pct_MT", "median")).round(1)
    print(per.sort_values(["environment", "spots"]).to_string())

    vals = X.data.astype(int)
    total = X.shape[0] * X.shape[1]
    print("\nhow often each count value occurs (all spots x all genes):")
    print(f"  0      {100 * (total - X.nnz) / total:6.2f}%")
    for v in [1, 2, 3, 5, 10]:
        print(f"  {v:<6} {100 * (vals == v).sum() / total:6.3f}%")
    print(f"  >10    {100 * (vals > 10).sum() / total:6.3f}%    max = {vals.max():,}")

    gene_tot = np.asarray(X.sum(0)).ravel()
    gene_det = np.asarray((X > 0).sum(0)).ravel() / X.shape[0]
    genes = pd.DataFrame({"symbol": adata.var_names, "ensembl": adata.var["gene_ids"].values,
                          "total_counts": gene_tot, "pct_spots_detected": 100 * gene_det})
    print("\ntop 15 genes by total counts:")
    print(genes.sort_values("total_counts", ascending=False).head(15).round(1).to_string(index=False))
    print(f"\ngenes never detected in any spot: {(gene_tot == 0).sum():,} of {len(genes):,}")
    print(f"genes detected in >=10% of spots: {(gene_det >= 0.10).sum():,}")

    print("\na real corner of the matrix (first 5 spots x 8 common genes):")
    common = [g for g in ["SFTPC", "SFTPB", "EPCAM", "PTPRC", "CD74", "COL1A1", "MALAT1", "MT-CO1"]
              if g in adata.var_names]
    print(pd.DataFrame(adata[:5, common].X.toarray().astype(int), index=adata.obs_names[:5],
                       columns=common).to_string())

    # ---------------------------------------------------------------- files
    obs.to_csv(out / "spots.csv")
    genes.to_csv(out / "genes.csv", index=False)
    adata.X = X
    adata.write(out / "all_sections.h5ad", compression="gzip")

    with mpdf.PdfPages(out / "plots.pdf") as pdf:
        fig, axes = plt.subplots(2, 2, figsize=(12, 9))
        for env, g in obs.groupby("environment"):
            axes[0, 0].hist(g["total_counts"], bins=100, alpha=.5, label=env, log=True)
            axes[0, 1].hist(g["n_genes"], bins=100, alpha=.5, label=env)
        axes[0, 0].axvline(C.GENE_COUNT_THRESH, color="k", ls="--", lw=1)
        axes[0, 0].set(xlabel="UMIs per spot", ylabel="spots (log)", title="library size per spot (dashed: 800 cut-off)")
        axes[0, 1].set(xlabel="genes detected per spot", ylabel="spots", title="genes per spot")
        axes[0, 0].legend(); axes[0, 1].legend()
        v, c = np.unique(np.minimum(vals, 50), return_counts=True)
        axes[1, 0].bar(v, c, width=1)
        axes[1, 0].set(yscale="log", xlabel="count value (non-zero only; 50 = 50+)", ylabel="entries (log)",
                       title=f"non-zero count values ({100 * X.nnz / total:.1f}% of entries are non-zero)")
        axes[1, 1].hist(100 * gene_det, bins=100, log=True)
        axes[1, 1].set(xlabel="% of spots where gene is detected", ylabel="genes (log)", title="gene detection rate")
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

        mean = np.asarray(X.mean(0)).ravel()
        sq = np.asarray(X.multiply(X).mean(0)).ravel()
        var = sq - mean ** 2
        keep = mean > 0
        fig, ax = plt.subplots(figsize=(7, 6))
        ax.loglog(mean[keep], var[keep], ".", ms=2, alpha=.3)
        lim = [mean[keep].min(), mean[keep].max()]
        ax.loglog(lim, lim, "r--", lw=1, label="variance = mean (Poisson)")
        ax.set(xlabel="mean count per spot", ylabel="variance", title="genes: variance > mean = overdispersed counts")
        ax.legend(); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

        per_sec = obs.groupby("sample")["total_counts"].median().sort_values()
        fig, ax = plt.subplots(figsize=(max(8, .3 * len(per_sec)), 5))
        colors = {"Tumour": "#d95f02", "Background": "#1b9e77", "Healthy": "#7570b3"}
        ax.bar(per_sec.index, per_sec.values,
               color=[colors.get(sheet.loc[s, "environment"], "grey") for s in per_sec.index])
        ax.set(ylabel="median UMIs per spot", title="sequencing depth differs between sections (batch effect)")
        plt.xticks(rotation=90); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

    print(f"\nwrote {out}/spots.csv, genes.csv, all_sections.h5ad, plots.pdf")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--samples", nargs="*")
    main(p.parse_args().samples)
