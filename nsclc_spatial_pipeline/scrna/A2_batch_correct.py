"""
Step A2 (repo: 01_preprocessing_annotation/2_batchCorrection/run_hvg_pca_harmony.py)

Per environment: normalise -> HVGs (batch-aware) -> scale -> PCA -> Harmony on the first 15 PCs -> kNN graph.

    python A2_batch_correct.py --env Tumour
    python A2_batch_correct.py --env Healthy_Background

Note on the original: it ran regress_out(total_counts, n_genes) on the log layer and then immediately
replaced X with the pre-regression scaled layer before PCA, so the regression never reached the
saved object. The saved object is therefore "PCA on scaled log data + Harmony on batch", which is
what this script does (no regression).
"""
import argparse

import harmonypy as hm
import numpy as np
import scanpy as sc

import sc_config as C


def main(env):
    a = sc.read_h5ad(C.SC_OUT / "A" / "10X_Lung_merged.h5ad")
    a = a[~a.obs["patient"].isin(C.EXCLUDE_PATIENTS_A)]
    a = a[(a.obs["environment"] == "Tumour") if env == "Tumour" else (a.obs["environment"] != "Tumour")].copy()
    a.obs["batch"] = a.obs["batch"].cat.remove_unused_categories()

    counts = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.raw = a
    sc.pp.highly_variable_genes(a, batch_key="batch", **C.HVG)
    print(env, "HVGs:", int(a.var["highly_variable"].sum()))
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=50, mask_var="highly_variable", random_state=C.SEED)

    ho = hm.run_harmony(a.obsm["X_pca"][:, : C.N_PCS], a.obs, C.HARMONY_KEYS,
                        max_iter_kmeans=25, max_iter_harmony=500, random_state=C.SEED)
    Z = np.asarray(ho.Z_corr)
    a.obsm["X_pca_harmonize"] = Z.T if Z.shape[0] == C.N_PCS else Z
    sc.pp.neighbors(a, use_rep="X_pca_harmonize", random_state=42)

    a.X = counts            # save raw counts in X, log-normalised in .raw (as the original)
    a.write(C.SC_OUT / "A" / f"10X_Lung_{env}_batchcorr.h5ad", compression="gzip")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--env", choices=["Tumour", "Healthy_Background"], required=True)
    main(p.parse_args().env)
