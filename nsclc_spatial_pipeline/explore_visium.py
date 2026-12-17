"""
Look at the raw Visium sections before any modelling (needs only step 00, not the scRNA reference).

    python explore_visium.py                        # all 40 sections
    python explore_visium.py --samples P10_T1 D1_1  # just these
    python explore_visium.py --genes EPCAM PTPRC    # your own marker genes

Writes to results/explore/:
  overview_HE.pdf          all H&E images on one page per environment
  sections/<ID>.pdf        per section: H&E, UMIs, genes, % MT, the 800-UMI filter, marker genes
  section_qc.csv           spots, median UMIs/genes, % spots under the 800-UMI cut-off, per section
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
from lib import sample_sheet, read_section

# Broad lung / NSCLC compartments
DEFAULT_GENES = [
    "EPCAM", "KRT5", "NKX2-1", "SFTPC",       # epithelium, squamous, lung adeno lineage, AT2
    "PTPRC", "CD68", "MS4A1", "CD3E",         # immune, macrophage, B, T
    "COL1A1", "PECAM1", "MKI67", "SPP1",      # fibroblast, endothelium, cycling, TAM marker
]


def overview(sheet, samples, out):
    with mpdf.PdfPages(out / "overview_HE.pdf") as pdf:
        for env in C.ENVIRONMENTS:
            ids = [s for s in sheet.loc[sheet["environment"] == env, "sample"] if s in samples]
            if not ids:
                continue
            ncol = 4
            nrow = int(np.ceil(len(ids) / ncol))
            fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 4 * nrow), squeeze=False)
            for ax in axes.ravel():
                ax.axis("off")
            for ax, s in zip(axes.ravel(), ids):
                img = next(iter(sc.read_visium(C.VISIUM_DIR / s, count_file="filtered_feature_bc_matrix.h5")
                                .uns["spatial"].values()))["images"]["lowres"]
                ax.imshow(img)
                row = sheet.set_index("sample").loc[s]
                ax.set_title(f"{s}  ({row['Patient_number']}, {row['Label']})", fontsize=10)
            fig.suptitle(env, fontsize=16)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)


def section_pdf(s, genes, out_dir):
    a = read_section(s)
    a.var_names = a.var["SYMBOL"].values
    a.var_names_make_unique()
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    a.obs["pass_800_UMI"] = np.where(a.obs["total_counts"] >= C.GENE_COUNT_THRESH, "kept", "removed")
    a.obs["pass_800_UMI"] = a.obs["pass_800_UMI"].astype("category")

    norm = a.copy()
    sc.pp.normalize_total(norm, target_sum=1e4)
    sc.pp.log1p(norm)
    present = [g for g in genes if g in norm.var_names]

    kw = dict(library_id=s, img_key="hires", size=1.4, show=False)
    with mpdf.PdfPages(out_dir / f"{s}.pdf") as pdf:
        sc.pl.spatial(a, color=None, title=f"{s}: H&E", **kw)
        pdf.savefig(); plt.close("all")
        sc.pl.spatial(a, color=["total_counts", "n_genes_by_counts", "pct_counts_mt", "pass_800_UMI"],
                      ncols=2, cmap="viridis", vmax="p99",
                      palette={"kept": "#2b8cbe", "removed": "#e34a33"}, **kw)
        pdf.savefig(); plt.close("all")
        for i in range(0, len(present), 6):
            sc.pl.spatial(norm, color=present[i:i + 6], ncols=3, cmap="magma", vmax="p99", **kw)
            pdf.savefig(); plt.close("all")

    o = a.obs
    return dict(sample=s, spots=a.n_obs, median_UMIs=o["total_counts"].median(),
                median_genes=o["n_genes_by_counts"].median(), median_pct_MT=o["pct_counts_mt"].median(),
                pct_spots_below_800_UMI=100 * (o["total_counts"] < C.GENE_COUNT_THRESH).mean(),
                markers_missing=",".join(sorted(set(genes) - set(present))))


def main(samples, genes):
    sheet = sample_sheet()
    samples = samples or sheet["sample"].tolist()
    out = C.OUT_DIR / "explore"
    (out / "sections").mkdir(parents=True, exist_ok=True)

    overview(sheet, set(samples), out)
    rows = []
    for s in samples:
        print("plotting", s)
        rows.append(section_pdf(s, genes, out / "sections"))
    qc = pd.DataFrame(rows).merge(sheet[["sample", "Patient_number", "environment", "Label"]], on="sample")
    qc.sort_values(["environment", "sample"]).to_csv(out / "section_qc.csv", index=False)
    print(qc[["sample", "environment", "spots", "median_UMIs", "median_genes",
              "pct_spots_below_800_UMI"]].round(1).to_string(index=False))
    print(f"\nPDFs in {out}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--samples", nargs="*")
    p.add_argument("--genes", nargs="*", default=DEFAULT_GENES)
    a = p.parse_args()
    main(a.samples, a.genes)
