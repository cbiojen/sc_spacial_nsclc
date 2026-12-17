"""
Check the two E-MTAB-13526 annotated objects before running step 01.

    python check_reference.py

Opens in backed mode (no full load) and reports, per file:
  - shape, and whether .X / .raw / layers hold raw integer counts (cell2location needs counts)
  - the obs columns step 01 expects, and the cell-type labels it will use / remove
"""
import numpy as np
import anndata as ad

import config as C


def looks_like_counts(X):
    sub = X[:2000]
    sub = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
    nz = sub[sub != 0]
    return nz.size > 0 and np.allclose(nz, np.round(nz)), (float(nz.min()), float(nz.max())) if nz.size else None


for key, path in C.SC_REFERENCE.items():
    print(f"\n===== {key}: {path}")
    if not path.exists():
        print("  MISSING")
        continue
    a = ad.read_h5ad(path, backed="r")
    print("  shape:", a.shape)
    ok, rng = looks_like_counts(a.X)
    print(f"  .X raw counts? {ok}  (nonzero range {rng})")
    if a.raw is not None:
        print("  .raw present:", a.raw.shape, "counts?", looks_like_counts(a.raw.X)[0])
    print("  layers:", [k for k in a.layers.keys() if k])
    print("  var_names look like:", list(a.var_names[:5]))
    for env, cfg in C.REFERENCE.items():
        if C.SC_REFERENCE[cfg["file"]] != path:
            continue
        need = [cfg["label_col"], C.SC_BATCH_KEY] + ([C.SC_ENV_KEY] if env != "Tumour" else [])
        missing = [c for c in need if c not in a.obs]
        print(f"  [{env}] required obs columns missing: {missing or 'none'}")
        if cfg["label_col"] in a.obs:
            vc = a.obs[cfg["label_col"]].value_counts()
            print(f"  [{env}] {len(vc)} labels in '{cfg['label_col']}'; 'remove' labels found: "
                  f"{[r for r in cfg['remove'] if r in vc.index]}")
        if env != "Tumour" and C.SC_ENV_KEY in a.obs:
            print(f"  [{env}] environment values:", a.obs[C.SC_ENV_KEY].value_counts().to_dict())
    print("  all obs columns:", list(a.obs.columns))
    a.file.close()
