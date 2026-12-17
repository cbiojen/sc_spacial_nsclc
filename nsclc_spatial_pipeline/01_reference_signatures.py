"""
Step 01 (repo: cell2location/estimate_expression_signatures.py + first half of run_cell2location.py)

Train the cell2location negative-binomial regression on the annotated scRNA-seq reference
and export per-cell-type expression signatures.

    python 01_reference_signatures.py --environment Tumour      # also Healthy, Background
"""
import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import torch
import cell2location
from cell2location.models import RegressionModel

import config as C
from lib import assert_counts


def main(env):
    torch.manual_seed(C.SEED)
    cfg = C.REFERENCE[env]
    path = C.SC_REFERENCE[cfg["file"]]
    if not path.exists():
        sys.exit(f"Reference not found: {path}\nSee README: the annotated scRNA-seq objects are a prerequisite.")
    adata = sc.read_h5ad(path)

    for col in (cfg["label_col"], C.SC_BATCH_KEY) + ((C.SC_ENV_KEY,) if env != "Tumour" else ()):
        if col not in adata.obs:
            sys.exit(f"{path.name} has no obs column '{col}'. Available: {list(adata.obs.columns)}")

    adata = adata[~adata.obs[cfg["label_col"]].isin(cfg["remove"])]
    if env != "Tumour":
        adata = adata[adata.obs[C.SC_ENV_KEY] == env]
    adata = adata[~adata.obs[cfg["label_col"]].isna()].copy()
    adata.obs["Cell types"] = adata.obs[cfg["label_col"]].astype(str)
    assert_counts(adata.X, path.name)
    print(f"{env}: {adata.n_obs} cells, {adata.obs['Cell types'].nunique()} cell types", file=sys.stderr)

    RegressionModel.setup_anndata(adata, batch_key=C.SC_BATCH_KEY, labels_key="Cell types")
    mod = RegressionModel(adata)
    # train_size=1: the regression model has no validation split
    mod.train(max_epochs=cfg["epochs"], batch_size=2500, train_size=1, lr=0.002)

    out = C.env_dir(env) / "regression_model"
    out.mkdir(parents=True, exist_ok=True)
    adata = mod.export_posterior(adata, sample_kwargs={"num_samples": C.C2L["num_posterior_samples"], "batch_size": 2500})
    mod.save(str(out), overwrite=True)
    adata.write(out / "sc.h5ad")

    factors = adata.uns["mod"]["factor_names"]
    cols = [f"means_per_cluster_mu_fg_{f}" for f in factors]
    src = adata.varm["means_per_cluster_mu_fg"] if "means_per_cluster_mu_fg" in adata.varm else adata.var
    sig = src[cols].copy()
    sig.columns = factors
    sig.to_csv(out / "signatures.csv")

    mod.history["elbo_train"].plot(logy=True)
    plt.xlabel("epoch"); plt.ylabel("-ELBO"); plt.title(f"Reference regression ({env})")
    plt.tight_layout(); plt.savefig(out / "ELBO_regression.png"); plt.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("-e", "--environment", choices=C.ENVIRONMENTS, required=True)
    main(p.parse_args().environment)
