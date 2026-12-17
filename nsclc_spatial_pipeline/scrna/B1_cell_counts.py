"""
Step B1 (new: the repo ships STab2_tumour.csv / STab2_BH.csv but no code that makes them)

Cell counts per sequencing sample x cell type = Supplementary Table 2. These feed
Pct_stats_new.R (Fig 1G-I, S1E-F, S4A), Correlations_and_clustering.R (Fig 2A, S4B-C) and
Cell_count_SFig1_plot.R.

Also compares your counts with the repo's copies (summed per patient x sorting) -> STab2_check.csv.
"""
from pathlib import Path

import pandas as pd

import sc_config as C
from sc_lib import load_obs

REPO = Path(__file__).parent / "metadata" / "repo_reference_tables"


def table(name):
    obs = load_obs(name)
    id_col = next((c for c in ("cellranger_id", "sangerID", "patient_sample") if c in obs), "patient_sample")
    sort_col = next((c for c in ("sorting", "Sorting") if c in obs), None)
    obs["Sorting"] = obs[sort_col].astype(str) if sort_col else "NA"
    tab = (obs.groupby(["patient", "Sorting", id_col, "celltype"], observed=True).size()
           .unstack("celltype", fill_value=0).reset_index()
           .rename(columns={"patient": "Patient", id_col: "CellRanger"}))
    return tab


def compare(mine, repo_file):
    if not repo_file.exists():
        return None
    repo = pd.read_csv(repo_file)
    cts = sorted((set(mine.columns) & set(repo.columns)) - {"Patient", "Sorting", "CellRanger"})
    a = mine.groupby(["Patient", "Sorting"])[cts].sum()
    b = repo.groupby(["Patient", "Sorting"])[cts].sum()
    a, b = a.align(b, fill_value=0)
    return pd.DataFrame({"cells_yours": a.sum(1), "cells_repo": b.sum(1),
                         "max_abs_diff_any_celltype": (a - b).abs().max(1)})


def main():
    checks = []
    for name, fname in [("Tumour", "STab2_tumour.csv"), ("Healthy_Background", "STab2_BH.csv")]:
        t = table(name)
        t.to_csv(C.out("_FIGURES", "STable_2", fname), index=False)
        c = compare(t, REPO / fname)
        if c is not None:
            c["object"] = name
            checks.append(c)
    if checks:
        chk = pd.concat(checks)
        chk.to_csv(C.out("_FIGURES", "STable_2", "STab2_check.csv"))
        print(f"STab2 vs repo: {int((chk['max_abs_diff_any_celltype'] == 0).sum())}/{len(chk)} "
              "patient x sorting rows identical")


if __name__ == "__main__":
    main()
