import re
import sys

import numpy as np
import pandas as pd
import scanpy as sc

import sc_config as C


def load_annotated(name, keep_removed=False):
    """Load a deposited annotated object (in memory) and add a uniform 'celltype' column."""
    path = C.ANNOTATED[name]
    if not path.exists():
        sys.exit(f"Missing {path} (download it from E-MTAB-13526 'Additional files').")
    a = sc.read_h5ad(path)
    col = C.LABEL_COL[name]
    if col not in a.obs:
        cands = [c for c in a.obs.columns if c.lower().startswith("cell types v")]
        sys.exit(f"{path.name}: no '{col}'. Candidates: {cands}. Fix LABEL_COL in sc_config.py.")
    if not keep_removed:
        a = a[~a.obs[col].isin(C.REMOVE[name])].copy()
    a.obs["celltype"] = a.obs[col].astype(str)
    return a


def load_obs(name, keep_removed=False):
    """Cell metadata only (fast, low memory): obs of the annotated object with a 'celltype' column."""
    path = C.ANNOTATED[name]
    if not path.exists():
        sys.exit(f"Missing {path} (download it from E-MTAB-13526 'Additional files').")
    a = sc.read_h5ad(path, backed="r")
    obs = a.obs.copy()
    a.file.close()
    col = C.LABEL_COL[name]
    if col not in obs:
        sys.exit(f"{path.name}: no '{col}'. Fix LABEL_COL in sc_config.py.")
    if not keep_removed:
        obs = obs[~obs[col].isin(C.REMOVE[name])]
    obs["celltype"] = obs[col].astype(str)
    return obs


def safe(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


def counts_matrix(a):
    """Raw counts from .X, falling back to layers['counts'] / .raw if .X is normalised."""
    for X in (a.X, a.layers.get("counts") if hasattr(a, "layers") else None):
        if X is None:
            continue
        sub = X[:500]
        v = sub.data if hasattr(sub, "data") else np.asarray(sub).ravel()
        if v.size == 0 or np.allclose(v, np.round(v)):
            return X
    sys.exit("No raw-count matrix found in .X or layers['counts'].")
