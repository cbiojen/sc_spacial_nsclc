"""
Step 08 (repo: downstream_analysis/c2_LR_colocalisation_plot.py) -> Fig 3E

L-R co-localising spots (red) on the H&E image, one PDF page per section, one PDF per label.
The original skipped Patient 17 (label NSCLC); this version plots every label.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.backends.backend_pdf as mpdf
import pandas as pd
import scanpy as sc

import config as C
from lib import sample_sheet, select_slide

PALETTE = {"True_True": "red", "True_False": "black", "False_True": "black", "False_False": "black"}


def main():
    out = C.downstream_dir() / "LRres"
    sheet = sample_sheet().set_index("sample")
    status = pd.read_csv(out / "lr_status_by_spot.csv.gz", index_col=0)
    mcc = pd.read_csv(out / "LRcolocalisation_MCC.csv", index_col=0)
    pdfs = {}
    for env in C.ENVIRONMENTS:
        adata = sc.read_h5ad(C.downstream_dir() / f"{env}_sp_cleaned.h5ad")
        for sec in sorted(adata.obs["sample"].unique()):
            label = sheet.loc[sec, "Label"]
            key = f"{label}_{sec}"
            sl = select_slide(adata, sec)
            st = status.loc[status["sample"] == sec].drop(columns="sample")
            cols = []
            for c in st.columns:
                lr = c.replace(" status", "")
                name = f"{sheet.loc[sec, 'Patient_number']}:{lr} MCC={mcc.loc[key, lr]:.3f}"
                sl.obs[name] = pd.Categorical(st.loc[sl.obs_names, c])
                cols.append(name)
            if label not in pdfs:
                pdfs[label] = mpdf.PdfPages(out / f"LRcolocalisation_bysec_{label}.pdf")
            sc.pl.spatial(sl, color=cols, palette=PALETTE, library_id=sec, size=1.3, ncols=3,
                          img_key="hires", show=False)
            pdfs[label].savefig(); plt.close("all")
    for p in pdfs.values():
        p.close()


if __name__ == "__main__":
    main()
