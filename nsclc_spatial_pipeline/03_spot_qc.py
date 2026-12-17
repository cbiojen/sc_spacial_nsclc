"""
Step 03 (repo: downstream_analysis/a1_spatial_qc.py)

Keep spots with UMI sum >= 800, attach q05 abundances, write <env>_sp_cleaned.h5ad.

    python 03_spot_qc.py [--plots]
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.backends.backend_pdf as mpdf
import numpy as np
import pandas as pd
import scanpy as sc

import config as C
from lib import select_slide, abundance_table


def main(plots):
    out = C.downstream_dir()
    summaries = []
    pdf = mpdf.PdfPages(out / "qc_plots_persection.pdf") if plots else None
    for env in C.ENVIRONMENTS:
        adata = sc.read_h5ad(C.env_dir(env) / "spatial_model" / "sp.h5ad")
        abd = abundance_table(adata)
        adata.obs[[f"{ct} abd" for ct in abd.columns]] = abd.values
        if C.QC_UMI_BASIS == "mapped_genes":
            adata.obs["total_gene_counts"] = np.asarray(adata.X.sum(1)).ravel()
        else:
            adata.obs["total_gene_counts"] = adata.obs["total_counts_all_genes"]
        adata.obs["total_cell_counts"] = abd.sum(1).values

        before = adata.obs["sample"].value_counts()
        adata = adata[adata.obs["total_gene_counts"] >= C.GENE_COUNT_THRESH].copy()
        after = adata.obs["sample"].value_counts()
        s = pd.DataFrame({"before": before, "after": after}).fillna(0)
        s["kept percent"] = 100 * s["after"] / s["before"]
        s["environment"] = env
        summaries.append(s)
        adata.write(out / f"{env}_sp_cleaned.h5ad", compression="gzip")

        if pdf:
            for sec in adata.obs["sample"].unique():
                sl = select_slide(adata, sec)
                fig, axes = plt.subplots(2, 1, figsize=(12, 8))
                for ax, v in zip(axes, ["total_gene_counts", "total_cell_counts"]):
                    ax.hist(sl.obs[v], bins=100); ax.set_xlabel(v); ax.set_ylabel("spots")
                fig.suptitle(sec); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
                sc.pl.spatial(sl, color=[f"{ct} abd" for ct in abd.columns], img_key="hires",
                              cmap="magma", ncols=4, size=1.3, vmin=0, vmax="p99.2",
                              library_id=sec, show=False)
                pdf.savefig(); plt.close("all")
    if pdf:
        pdf.close()
    pd.concat(summaries).sort_values("kept percent").to_csv(out / "QC_summary.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--plots", action="store_true", help="per-section QC + abundance maps (slow)")
    main(p.parse_args().plots)
