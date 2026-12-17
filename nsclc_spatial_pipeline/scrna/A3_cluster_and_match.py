"""
Step A3 (repo: 01_preprocessing_annotation/3_clustering/run_clustering_heatmap.py, + a new check)

1. UMAP + Leiden (resolution 1) + Wilcoxon markers (genes in >= 30% of cluster cells), as the original.
2. The manual annotation rounds cannot be rerun from code, so instead:
   * match each rebuilt sample to a published patient_sample by cell-barcode overlap,
   * copy the published label onto every rebuilt cell found in the published object,
   * label the rest by majority vote of their 15 nearest labelled neighbours (Harmony space),
   * report how many cells were recovered and how Leiden clusters line up with published labels.

    python A3_cluster_and_match.py --env Tumour
Outputs in SC_OUT/A/: 10X_Lung_<env>_rebuilt_annotated.h5ad, match_report_<env>.csv,
markers_leiden_<env>.csv, leiden_vs_published_<env>.csv
"""
import argparse
import re
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors

import sc_config as C
from sc_lib import load_obs

CORE = re.compile(r"^([ACGTN]+-\d+)")


def core_barcode(names):
    return pd.Index([m.group(1) if (m := CORE.match(n)) else n for n in names])


def main(env):
    d = C.SC_OUT / "A"
    a = sc.read_h5ad(d / f"10X_Lung_{env}_batchcorr.h5ad")

    sc.tl.umap(a, random_state=10)
    sc.tl.leiden(a, resolution=C.LEIDEN_RESOLUTION, key_added="leiden", random_state=0)
    sc.tl.rank_genes_groups(a, "leiden", method="wilcoxon", n_genes=100, corr_method="bonferroni",
                            key_added="rgg", use_raw=True)
    sc.tl.filter_rank_genes_groups(a, key="rgg", key_added="rgg_f", min_in_group_fraction=0.3,
                                   min_fold_change=0.0, max_out_group_fraction=1)
    pd.DataFrame(a.uns["rgg_f"]["names"]).to_csv(d / f"markers_leiden_{env}.csv")

    # ---- match to the published object
    pub_obs = load_obs(env, keep_removed=True)[["patient_sample", "celltype"]]
    pub_obs["bc"] = core_barcode(pub_obs.index)
    a.obs["bc"] = core_barcode(a.obs["_raw_name"] if "_raw_name" in a.obs else a.obs_names)

    pub_sets = {ps: set(g["bc"]) for ps, g in pub_obs.groupby("patient_sample", observed=True)}
    mapping, rows = {}, []
    for s, g in a.obs.groupby("patient_sample", observed=True):
        bcs = set(g["bc"])
        best = max(pub_sets, key=lambda ps: len(bcs & pub_sets[ps]))
        ov = len(bcs & pub_sets[best])
        mapping[s] = best if ov else None
        rows.append(dict(rebuilt=s, published=best if ov else None, rebuilt_cells=len(bcs),
                         published_cells=len(pub_sets[best]), shared=ov,
                         pct_of_published_recovered=100 * ov / max(1, len(pub_sets[best]))))
    rep = pd.DataFrame(rows)
    rep.to_csv(d / f"match_report_{env}.csv", index=False)
    print(rep.to_string(index=False), file=sys.stderr)

    key_pub = pub_obs["patient_sample"].astype(str) + "|" + pub_obs["bc"]
    lab = pd.Series(pub_obs["celltype"].values, index=key_pub)
    lab = lab[~lab.index.duplicated()]
    key = a.obs["patient_sample"].map(mapping).astype(str) + "|" + a.obs["bc"]
    a.obs["published_patient_sample"] = a.obs["patient_sample"].map(mapping)
    a.obs["celltype"] = key.map(lab).values
    a.obs["label_source"] = np.where(a.obs["celltype"].notna(), "barcode_match", "knn_transfer")

    known = a.obs["celltype"].notna().values
    if (~known).any() and known.any():
        X = a.obsm["X_pca_harmonize"]
        nn = NearestNeighbors(n_neighbors=15).fit(X[known])
        _, idx = nn.kneighbors(X[~known])
        ref = a.obs["celltype"].values[known]
        a.obs.loc[~known, "celltype"] = [pd.Series(ref[i]).mode().iloc[0] for i in idx]
    print(f"{env}: {known.mean():.1%} of rebuilt cells matched by barcode", file=sys.stderr)

    m = a.obs["label_source"] == "barcode_match"
    ari = adjusted_rand_score(a.obs.loc[m, "leiden"], a.obs.loc[m, "celltype"])
    pd.crosstab(a.obs["leiden"], a.obs["celltype"]).to_csv(d / f"leiden_vs_published_{env}.csv")
    print(f"{env}: ARI(leiden, published labels) = {ari:.3f}", file=sys.stderr)

    a.obs[C.LABEL_COL[env]] = a.obs["celltype"]
    a.write(d / f"10X_Lung_{env}_rebuilt_annotated.h5ad", compression="gzip")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--env", choices=["Tumour", "Healthy_Background"], required=True)
    main(p.parse_args().env)
