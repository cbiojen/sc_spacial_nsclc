"""
Step B4 (repo: 05_DEA/5_Pseudobulk_DE_Analysis.ipynb, generalised to every comparison the R scripts read)

For one cell type and two conditions: downsample the larger condition to the size of the smaller,
sum counts per patient (pseudobulk), add a pseudocount of 1, run DESeq2 (~ Condition + patient),
repeat 101 times and take the element-wise median of the result table.

    python B4_pseudobulk_dea.py --set tvsbh        # Tumour vs Background, DEA_TvsBH.R (Fig 4D, 5B-C)
    python B4_pseudobulk_dea.py --set luad_lusc    # DEA_LUAD_vs_LUSC.R
    python B4_pseudobulk_dea.py --set intratumour  # DEA_Intratumour.R (Fig 5I-J) + Downsampling_iteration.R (Fig S6)
    python B4_pseudobulk_dea.py --set tvsbh --only "AT2 cells" --iterations 5   # quick test

Changes from the notebook:
  * seeded RNG (the notebook used random.randrange without a seed, so no two runs match)
  * pydeseq2 instead of R DESeq2 via rpy2 (--engine rpy2 keeps R DESeq2; needs R + DESeq2 + rpy2)
  * LUAD vs LUSC has each patient in one group only, so '~ Condition + patient' is not estimable;
    the patient term is dropped automatically whenever it would make the design rank-deficient
"""
import argparse
import sys

import numpy as np
import pandas as pd

import sc_config as C
from sc_lib import load_annotated, counts_matrix


def pseudobulk(a, idx, cond):
    X = counts_matrix(a)[idx]
    pats = a.obs["patient"].values[idx]
    rows, names = [], []
    for p in pd.unique(pats):
        rows.append(np.asarray(X[pats == p].sum(0)).ravel()); names.append(f"{p}.{cond}")
    counts = pd.DataFrame(rows, index=names, columns=a.var_names)
    meta = pd.DataFrame({"patient": [n.rsplit(".", 1)[0] for n in names], "Condition": cond}, index=names)
    return counts, meta


def design_terms(meta):
    X = pd.get_dummies(meta[["Condition", "patient"]], drop_first=True).astype(float)
    X.insert(0, "Intercept", 1.0)
    return ["patient", "Condition"] if np.linalg.matrix_rank(X.values) == X.shape[1] else ["Condition"]


def run_pydeseq2(counts, meta, terms, case, ctrl):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    meta = meta.copy()
    meta["Condition"] = pd.Categorical(meta["Condition"], [ctrl, case])
    try:
        dds = DeseqDataSet(counts=counts, metadata=meta, design="~" + " + ".join(terms), quiet=True)
    except TypeError:     # pydeseq2 < 0.5
        dds = DeseqDataSet(counts=counts, metadata=meta, design_factors=terms, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["Condition", case, ctrl], quiet=True)
    st.summary()
    return st.results_df[["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]]


def run_rpy2(counts, meta, terms, case, ctrl):
    import rpy2.robjects as ro
    from rpy2.robjects import pandas2ri
    from rpy2.robjects.packages import importr
    importr("DESeq2")
    with (ro.default_converter + pandas2ri.converter).context():
        ro.globalenv["cts"] = counts.T.astype(int)
        ro.globalenv["meta"] = meta
    ro.r(f"""
      meta$Condition <- factor(meta$Condition, levels = c("{ctrl}", "{case}"))
      dds <- DESeqDataSetFromMatrix(round(as.matrix(cts)), meta, ~ {' + '.join(reversed(terms))})
      dds <- DESeq(dds, quiet = TRUE)
      res <- as.data.frame(results(dds, contrast = c("Condition", "{case}", "{ctrl}")))
    """)
    with (ro.default_converter + pandas2ri.converter).context():
        res = ro.conversion.get_conversion().rpy2py(ro.r("res"))
    return res[["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]]


def compare(a_case, idx_case, a_ctrl, idx_ctrl, case, ctrl, n_iter, engine, seed, keep_iters=False):
    rng = np.random.default_rng(seed)
    run = run_pydeseq2 if engine == "pydeseq2" else run_rpy2
    genes = a_case.var_names.intersection(a_ctrl.var_names)
    results = []
    for it in range(n_iter):
        i1, i2 = idx_case, idx_ctrl
        if len(i1) > len(i2):
            i1 = rng.choice(i1, size=len(i2), replace=False)
        elif len(i2) > len(i1):
            i2 = rng.choice(i2, size=len(i1), replace=False)
        c1, m1 = pseudobulk(a_case, np.sort(i1), case)
        c2, m2 = pseudobulk(a_ctrl, np.sort(i2), ctrl)
        counts = pd.concat([c1[genes], c2[genes]]).fillna(0) + 1     # pseudocount = 1 (as the notebook)
        meta = pd.concat([m1, m2])
        res = run(counts.round().astype(int), meta, design_terms(meta), case, ctrl)
        results.append(res.reindex(genes))
        print(f"  iteration {it + 1}/{n_iter}", file=sys.stderr, end="\r")
    med = pd.DataFrame(np.nanmedian(np.stack([r.to_numpy(float) for r in results]), axis=0),
                       index=genes, columns=results[0].columns)
    return med, (results if keep_iters else None)


def subset(a, celltype):
    m = (a.obs["celltype"] == celltype) & ~a.obs["patient"].isin(C.DEA_EXCLUDE)
    return np.where(m.values)[0]


def main(which, only, n_iter, engine):
    out_root = C.RES / C.DEA_DIR
    if which == "tvsbh":
        t, hb = load_annotated("Tumour"), load_annotated("Healthy_Background")
        hb_bg = hb.obs["environment"].astype(str).str.startswith("Background").values if "environment" in hb.obs \
            else ~hb.obs["patient"].str.startswith("Donor").values
        for ct, stem in C.DEA_TVSBH.items():
            if only and ct != only:
                continue
            i_t, i_b = subset(t, ct), np.intersect1d(subset(hb, ct), np.where(hb_bg)[0])
            if min(len(i_t), len(i_b)) == 0:
                print(f"skip {ct}: no cells", file=sys.stderr); continue
            print(f"{ct}: {len(i_t)} tumour vs {len(i_b)} background cells", file=sys.stderr)
            med, _ = compare(t, i_t, hb, i_b, "Cancer", "Control", n_iter, engine, C.SEED)
            med.to_csv(C.out(C.DEA_DIR, "TvsBH_final_data", f"Cluster{n_iter}iter_{stem}.csv"))

    elif which == "luad_lusc":
        t = load_annotated("Tumour")
        for ct, stem in C.DEA_LUAD_LUSC.items():
            if only and ct != only:
                continue
            base = subset(t, ct)
            pat = t.obs["patient"].values[base]
            i_sc, i_ad = base[np.isin(pat, C.LUSC)], base[np.isin(pat, C.LUAD)]
            print(f"{ct}: {len(i_sc)} LUSC vs {len(i_ad)} LUAD cells", file=sys.stderr)
            med, _ = compare(t, i_sc, t, i_ad, "LUSC", "LUAD", n_iter, engine, C.SEED)
            med.to_csv(C.out(C.DEA_DIR, "LUAD_LUSC", f"Cluster{n_iter}iter_{stem}_LUSC_vs_LUAD.csv"))

    elif which == "intratumour":
        t = load_annotated("Tumour")
        pairs = list(C.DEA_INTRATUMOUR) + [C.DEA_ITERATION_XLSX]
        for a_key, b_key in pairs:
            if only and only not in (C.INTRA[a_key], C.INTRA[b_key]):
                continue
            keep = (a_key, b_key) == C.DEA_ITERATION_XLSX
            med, iters = compare(t, subset(t, C.INTRA[a_key]), t, subset(t, C.INTRA[b_key]),
                                 a_key, b_key, n_iter, engine, C.SEED, keep_iters=keep)
            if keep:   # Downsampling_iteration.R reads one sheet per iteration
                with pd.ExcelWriter(C.out(C.DEA_DIR, "Intratumour",
                                          "pandas_multiple_Cluster1_Cancer_CAMLsvsSTAB1_AIM.xlsx")) as xw:
                    for i, r in enumerate(iters):
                        r.to_excel(xw, sheet_name=str(i))
            else:
                med.to_csv(C.out(C.DEA_DIR, "Intratumour", f"Cluster{n_iter}iter_Cancer_{a_key}_Vs_{b_key}.csv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--set", dest="which", choices=["tvsbh", "luad_lusc", "intratumour"], required=True)
    p.add_argument("--only", help="run a single cell type")
    p.add_argument("--iterations", type=int, default=C.DEA_ITER)
    p.add_argument("--engine", choices=["pydeseq2", "rpy2"], default="pydeseq2")
    a = p.parse_args()
    main(a.which, a.only, a.iterations, a.engine)
