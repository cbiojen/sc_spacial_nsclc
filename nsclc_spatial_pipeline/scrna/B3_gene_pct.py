"""
Step B3 (repo: 09_small_issues/ComputeCellProportion/c1_genes_above_30pct.py + c2_genes_above_30pct_tumour.py)

Fraction of cells with >0 counts per gene per cell type. The DEA R scripts keep DEGs expressed in >= 30%.
Uses all labels, including '(to remove)' ones, exactly as the original. Writes to the paths the R scripts read,
and compares with the repo's copies (max absolute difference).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

import sc_config as C
from sc_lib import load_annotated, counts_matrix

REPO = Path(__file__).parent / "metadata" / "repo_reference_tables"


def pct_table(a, mask=None):
    X = counts_matrix(a)
    labels = a.obs["celltype"].values
    if mask is not None:
        X, labels = X[mask], labels[mask]
    X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
    cols = {}
    for ct in pd.unique(labels):
        idx = np.where(labels == ct)[0]
        cols[ct] = np.asarray((X[idx] > 0).sum(0)).ravel() / len(idx)
    return pd.DataFrame(cols, index=a.var_names)


def check(mine, fname):
    f = REPO / fname
    if f.exists():
        repo = pd.read_csv(f, index_col=0)
        g = mine.index.intersection(repo.index); c = mine.columns.intersection(repo.columns)
        d = (mine.loc[g, c] - repo.loc[g, c]).abs().to_numpy().max() if len(g) and len(c) else np.nan
        print(f"{fname}: {len(g)} shared genes, {len(c)} shared cell types, max |diff| = {d:.4g}")


def main():
    for name in ["Tumour", "Healthy_Background"]:
        a = load_annotated(name, keep_removed=True)
        t = pct_table(a)
        fname = f"{name}_genes_exp_pct.csv"
        t.to_csv(C.out(C.DEA_DIR, fname)); check(t, fname)
        if name == "Tumour":
            for sub, pts in [("LUAD", C.LUAD), ("LUSC", C.LUSC)]:
                t = pct_table(a, a.obs["patient"].isin(pts).values)
                fname = f"{sub}_genes_exp_pct_bysubtype.csv"
                t.to_csv(C.out(C.DEA_DIR, "LUAD_LUSC", fname)); check(t, fname)
        del a


if __name__ == "__main__":
    main()
