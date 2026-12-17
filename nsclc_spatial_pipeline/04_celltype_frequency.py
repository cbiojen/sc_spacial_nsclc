"""
Step 04 (repo: downstream_analysis/b1_summarise_frequency.py)

Sum q05 abundance per cell type per section -> cell_type_frequencies.csv (input to Fig 3A/3B, 4C/4G R script).
Also reproduces the original Mann-Whitney test, which compares ENV_LST[0] vs ENV_LST[1],
i.e. Healthy vs Background sections (not Tumour). The Tumour vs Background stats for the
figures are computed per patient in R/09_abundance_figures.R.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import fdrcorrection

import config as C
from lib import abundance_table


def main():
    out = C.downstream_dir()
    frames = []
    for env in C.ENVIRONMENTS:
        adata = sc.read_h5ad(out / f"{env}_sp_cleaned.h5ad")
        abd = abundance_table(adata)
        abd["sample"] = adata.obs["sample"].values
        f = abd.groupby("sample").sum().reset_index().melt(id_vars="sample", var_name="cell type", value_name="abundance")
        f["environment"] = env
        frames.append(f)
    freq = pd.concat(frames, ignore_index=True)
    freq.to_csv(out / "cell_type_frequencies.csv", index=False)

    a, b = C.ENVIRONMENTS[0], C.ENVIRONMENTS[1]
    pvals = {}
    for ct, g in freq.groupby("cell type"):
        x = g.loc[g["environment"] == a, "abundance"]
        y = g.loc[g["environment"] == b, "abundance"]
        if len(x) and len(y):
            pvals[ct] = mannwhitneyu(x, y, method="exact").pvalue
    res = pd.DataFrame.from_dict(pvals, orient="index", columns=["p.raw"])
    res["p.adj (FDR)"] = fdrcorrection(res["p.raw"])[1]
    res.sort_values(["p.adj (FDR)", "p.raw"]).to_csv(out / f"wilcoxon_celltype_frequency_{a}_vs_{b}.csv")

    order = list(res.sort_values("p.adj (FDR)").index) + sorted(set(freq["cell type"]) - set(res.index))
    plt.figure(figsize=(15, max(8, 0.3 * len(order))))
    sns.boxplot(data=freq, y="cell type", x="abundance", hue="environment", order=order, orient="h")
    plt.tight_layout(); plt.savefig(out / "boxplots_celltype_frequency_by_environment.pdf"); plt.close()


if __name__ == "__main__":
    main()
