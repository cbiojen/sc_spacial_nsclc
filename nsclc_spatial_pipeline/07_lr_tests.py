"""
Step 07 (repo: downstream_analysis/c3_LR_colocalisation_test.py) -> input to Fig 3C-D

Per patient: chi-square on [co-localising, not] spot counts, tumour sections vs background sections.
Plus LUAD vs LUSC (all sections pooled).
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests

import config as C
from lib import sample_sheet


def chi2_p(table):
    t = np.asarray(table, dtype=float)
    if (t.sum(0) == 0).any() or (t.sum(1) == 0).any():
        return np.nan
    return chi2_contingency(t)[1]


def main():
    out = C.downstream_dir() / "LRres"
    sheet = sample_sheet()
    sheet["key"] = sheet["Label"] + "_" + sheet["sample"]
    spots = pd.read_csv(out / "LRcolocalisation_SpotNumbers.csv", index_col=0)
    pairs = [c for c in spots.columns if not c.startswith("not(")]

    rows = []
    for patient, g in sheet[sheet["Patient_number"].str.startswith("Patient")].groupby("Patient_number"):
        normal = g.loc[g["environment"] == "Background", "key"]
        tumour = g.loc[g["environment"] == "Tumour", "key"]
        label = g.loc[g["environment"] == "Tumour", "Label"].iloc[0]
        for lr in pairs:
            cols = [lr, f"not({lr})"]
            p = chi2_p([spots.loc[normal, cols].sum().values, spots.loc[tumour, cols].sum().values])
            rows.append(dict(L_R=lr, **{"p-value": p}, Patient=patient, Label=label))
    res = pd.DataFrame(rows)
    ok = res["p-value"].notna()
    res["p-adj"] = np.nan
    res.loc[ok, "p-adj"] = multipletests(res.loc[ok, "p-value"], method="bonferroni")[1]
    res.sort_values(["p-adj", "p-value"]).reset_index(drop=True).to_csv(out / "LRcolocalisation_Chi2_TvsB.csv")

    luad = spots[spots.index.str.startswith("LUAD")].sum()
    lusc = spots[spots.index.str.startswith("LUSC")].sum()
    r2 = pd.DataFrame({"L_R": pairs,
                       "p-value": [chi2_p([[luad[lr], lusc[lr]], [luad[f"not({lr})"], lusc[f"not({lr})"]]]) for lr in pairs]})
    ok = r2["p-value"].notna()
    r2["p-adj"] = np.nan
    r2.loc[ok, "p-adj"] = multipletests(r2.loc[ok, "p-value"], method="bonferroni")[1]
    r2.sort_values(["p-adj", "p-value"]).to_csv(out / "LRcolocalisation_Chi2_LUADvsLUSC.csv", index=False)


if __name__ == "__main__":
    main()
