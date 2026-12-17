"""
Step 06 (repo: downstream_analysis/c1_LR_colocalisation.py)

Per section: a gene is "present" in a spot if its UMI count > that section's median for the gene.
An L-R pair co-localises in a spot when both genes are present.

Outputs (in <downstream>/LRres/):
  LRcolocalisation_SpotNumbers.csv            spots with / without co-localisation, per section
  LRcolocalisation_MCC.csv                    Matthews correlation of L and R presence, per section
  LRcolocalisation_BinarisationThresholds.csv per-gene medians
  LRcolocalisation_SpotPercentage_TvsB.csv    NEW: the input c4 expects; the repo ships it but no script makes it
  lr_status_by_spot.csv.gz                    per-spot status for 08_lr_spatial_plots.py
"""
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import matthews_corrcoef

import config as C
from lib import sample_sheet


def main():
    out = C.downstream_dir() / "LRres"
    out.mkdir(exist_ok=True)
    sheet = sample_sheet().set_index("sample")
    genes = sorted({g for lr in C.LR_PAIRS for g in lr})

    spots, mcc, thr, status = {}, {}, {}, []
    for env in C.ENVIRONMENTS:
        adata = sc.read_h5ad(C.downstream_dir() / f"{env}_sp_cleaned.h5ad")
        missing = [g for g in genes if g not in adata.var_names]
        if missing:
            print(f"WARNING {env}: genes not in mapped matrix (dropped when intersecting with the reference): {missing}",
                  file=sys.stderr)
        pairs = [(l, r) for l, r in C.LR_PAIRS if l not in missing and r not in missing]
        present_genes = [g for g in genes if g not in missing]
        for sec in adata.obs["sample"].unique():
            key = f"{sheet.loc[sec, 'Label']}_{sec}"
            sl = adata[adata.obs["sample"] == sec, present_genes]
            X = pd.DataFrame(sl.X.toarray() if hasattr(sl.X, "toarray") else np.asarray(sl.X),
                             index=sl.obs_names, columns=present_genes)
            med = X.median()
            pres = X.gt(med, axis=1)
            thr[key] = med.to_dict()
            spots[key], mcc[key] = {}, {}
            st = pd.DataFrame(index=X.index)
            for l, r in pairs:
                both = pres[l] & pres[r]
                spots[key][f"{l}_{r}"] = int(both.sum())
                spots[key][f"not({l}_{r})"] = int(len(both) - both.sum())
                mcc[key][f"{l}_{r}"] = matthews_corrcoef(pres[l], pres[r])
                st[f"{l}_{r} status"] = pres[l].astype(str) + "_" + pres[r].astype(str)
            st["sample"] = sec
            status.append(st)

    spots = pd.DataFrame.from_dict(spots, orient="index")
    spots.to_csv(out / "LRcolocalisation_SpotNumbers.csv")
    pd.DataFrame.from_dict(mcc, orient="index").to_csv(out / "LRcolocalisation_MCC.csv")
    pd.DataFrame.from_dict(thr, orient="index").to_csv(out / "LRcolocalisation_BinarisationThresholds.csv")
    pd.concat(status).to_csv(out / "lr_status_by_spot.csv.gz")

    # Reconstructed: % co-localising spots per patient x tissue (Tumour vs Background), the
    # format c4_LR_heatmap_and_boxplot.R reads (LR pairs as rows, Patient/Label header rows).
    sec = spots.index.str.split("_", n=1).str[1]
    meta = sheet.loc[sec]
    tb = meta["environment"].isin(["Tumour", "Background"]).values
    s = spots[tb].copy()
    s["Patient"] = meta.loc[tb, "Patient_number"].values
    s["Label"] = meta.loc[tb, "environment"].values
    agg = s.groupby(["Patient", "Label"]).sum()
    lr_cols = [c for c in spots.columns if not c.startswith("not(")]
    pct = pd.DataFrame({c: 100 * agg[c] / (agg[c] + agg[f"not({c})"]) for c in lr_cols})
    pct = pct.sort_index().T
    header = pd.DataFrame([pct.columns.get_level_values(0), pct.columns.get_level_values(1)],
                          index=["Patient", "Label"], columns=pct.columns)
    table = pd.concat([header, pct.astype(object)])
    table.to_csv(out / "LRcolocalisation_SpotPercentage_TvsB.csv", header=False)


if __name__ == "__main__":
    main()
