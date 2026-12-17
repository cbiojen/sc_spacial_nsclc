"""
Step 05 (repo: downstream_analysis/b3_retrieve_colocalisation.py + b4_NMF_colocation.py) -> Fig 4H-I

  * per-spot cell-type percentages + correlation dendrogram per environment
  * cell2location NMF co-location model, n_fact 7..10

    python 05_colocalisation.py [--skip-nmf]
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist

import config as C
from lib import abundance_table

HIGHLIGHT = {"CAMLs", "AT2 cells", "Anti-inflammatory macrophages"}


def main(skip_nmf):
    out = C.downstream_dir()
    fig, axes = plt.subplots(1, 3, figsize=(20, 12))
    for ax, env in zip(axes, C.ENVIRONMENTS):
        adata = sc.read_h5ad(out / f"{env}_sp_cleaned.h5ad")
        pct = abundance_table(adata)
        pct = pct.div(pct.sum(1), axis=0) * 100
        pct.to_csv(out / f"celltype_percentage_perspot_{env}.csv")
        Z = linkage(pdist(pct.T.values, metric="correlation"), method="complete")
        dendrogram(Z, labels=list(pct.columns), orientation="left", leaf_font_size=12, ax=ax)
        for lbl in ax.get_ymajorticklabels():
            lbl.set_color("red" if lbl.get_text() in HIGHLIGHT else "black")
        ax.set_title(env, loc="left")
        for s in ("right", "top", "left"):
            ax.spines[s].set_visible(False)
    plt.tight_layout(); plt.savefig(out / "celltype_colocalisation.pdf"); plt.close()

    if skip_nmf:
        return
    from cell2location import run_colocation
    for env in C.ENVIRONMENTS:
        adata = sc.read_h5ad(out / f"{env}_sp_cleaned.h5ad")
        d = out / f"colocation_model_{env}"
        d.mkdir(exist_ok=True)
        run_colocation(adata, model_name="CoLocatedGroupsSklearnNMF",
                       train_args={"n_fact": np.array(C.NMF_N_FACT), "sample_name_col": "sample",
                                   "n_restarts": C.NMF_RESTARTS},
                       export_args={"path": f"{d}/"})


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--skip-nmf", action="store_true")
    main(p.parse_args().skip_nmf)
