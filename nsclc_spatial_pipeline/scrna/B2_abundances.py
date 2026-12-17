"""
Step B2 (repo: 02_celltype_abundances/calculate_abundances.py + test_diff.ipynb)

Within each broad group, % of each fine cell type per patient (CD235a- sorted cells only),
Tumour vs Healthy+Background, Mann-Whitney + Bonferroni.

Fixes: the original divided by zero for a patient with no cells of a broad type (now skipped), and
dropped the patient labels from its per-patient JSON (now kept).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

import sc_config as C
from sc_lib import load_obs

GROUPS = ["NK cells", "DCs", "B cells", "T cells", "Immature myeloid cells", "Anti-inflammatory macrophages",
          "Pro-inflammatory macrophages", "Mast cells", "CAMLs", "Stroma"]


def per_patient(name):
    obs = load_obs(name)
    obs = obs[obs["sorting"].astype(str) == "CD235a-"][["patient", "celltype"]].copy()
    obs["broad"] = obs["celltype"].map(C.BROAD)
    unmapped = sorted(set(obs.loc[obs["broad"].isna(), "celltype"]))
    if unmapped:
        print(f"{name}: labels without a broad group (ignored): {unmapped}")
    n = obs.groupby(["broad", "patient", "celltype"], observed=True).size().rename("n").reset_index()
    n["pct"] = 100 * n["n"] / n.groupby(["broad", "patient"])["n"].transform("sum")
    n["env"] = name
    return n


def main():
    df = pd.concat([per_patient("Tumour"), per_patient("Healthy_Background")])
    out_dir = C.out("abundance_res", "x").parent
    df.to_csv(out_dir / "abundances_per_patient.csv", index=False)

    pvals, figs = {}, []
    for g in GROUPS:
        sub = df[df["broad"] == g]
        if sub.empty:
            continue
        wide = sub.pivot_table(index=["env", "patient"], columns="celltype", values="pct", fill_value=0)
        wide.to_csv(out_dir / f"{g.replace(' ', '_')}.percentages.csv")
        for ct in wide.columns:
            x = wide.loc["Healthy_Background", ct] if "Healthy_Background" in wide.index.get_level_values(0) else []
            y = wide.loc["Tumour", ct] if "Tumour" in wide.index.get_level_values(0) else []
            if len(x) and len(y):
                pvals[ct] = mannwhitneyu(x, y, method="auto").pvalue
        pooled = sub.groupby(["env", "celltype"])["n"].sum().unstack(fill_value=0)
        (100 * pooled.div(pooled.sum(1), axis=0)).plot(kind="bar", stacked=True, rot=0, figsize=(15, 10))
        plt.title(f"{g}: cell type abundances [%], CD235a- sorting"); plt.legend(loc="best")
        plt.savefig(out_dir / f"Lung_Cell_Abundances_CD235a_{g.replace(' ', '_')}.pdf"); plt.close()

    res = pd.DataFrame.from_dict(pvals, orient="index", columns=["p.raw"])
    res["p.adj"] = multipletests(res["p.raw"], method="bonferroni")[1]
    res.sort_values(["p.adj", "p.raw"]).to_csv(out_dir / "summarised_pvalues.csv")


if __name__ == "__main__":
    main()
