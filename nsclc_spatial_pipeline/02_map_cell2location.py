"""
Step 02 (repo: cell2location/run_cell2location.py)

Deconvolve every Visium section of one environment against that environment's signatures.

    python 02_map_cell2location.py --environment Tumour
"""
import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
import cell2location

import config as C
from lib import read_environment, assert_counts


def main(env):
    torch.manual_seed(C.SEED)
    sig_path = C.env_dir(env) / "regression_model" / "signatures.csv"
    if not sig_path.exists():
        sys.exit(f"Missing {sig_path}; run 01_reference_signatures.py -e {env}")
    inf_aver = pd.read_csv(sig_path, index_col=0)

    adata = read_environment(env)
    assert_counts(adata.X, f"Visium {env}")

    # Drop mitochondrial genes for mapping (counts kept in obsm, as in the original)
    mt = adata.var["SYMBOL"].str.startswith("MT-").values
    adata.obsm["MT"] = adata[:, mt].X.toarray()
    adata = adata[:, ~mt].copy()

    # Index genes by symbol to match the reference
    adata.var_names = adata.var["SYMBOL"].values
    adata.var_names_make_unique()
    shared = np.intersect1d(adata.var_names, inf_aver.index)
    print(f"{env}: {adata.n_obs} spots, {len(shared)} genes shared with reference", file=sys.stderr)
    adata = adata[:, adata.var_names.isin(shared)].copy()
    inf_aver = inf_aver.loc[adata.var_names]
    adata.obs["total_counts_mapped_genes"] = np.asarray(adata.X.sum(1)).ravel()

    cell2location.models.Cell2location.setup_anndata(adata=adata, batch_key="sample")
    mod = cell2location.models.Cell2location(
        adata, cell_state_df=inf_aver,
        N_cells_per_location=C.C2L["N_cells_per_location"],
        detection_alpha=C.C2L["detection_alpha"],
    )
    mod.train(max_epochs=C.C2L["max_epochs"], batch_size=C.C2L["batch_size"], train_size=1)

    out = C.env_dir(env) / "spatial_model"
    out.mkdir(parents=True, exist_ok=True)
    adata = mod.export_posterior(adata, sample_kwargs={"num_samples": C.C2L["num_posterior_samples"],
                                                       "batch_size": C.C2L["batch_size"]})
    mod.save(str(out), overwrite=True)
    adata.write(out / "sp.h5ad")

    mod.history["elbo_train"].plot(logy=True)
    plt.xlabel("epoch"); plt.ylabel("-ELBO"); plt.title(f"cell2location ({env})")
    plt.tight_layout(); plt.savefig(out / "ELBO_cell2location.png"); plt.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("-e", "--environment", choices=C.ENVIRONMENTS, required=True)
    main(p.parse_args().environment)
