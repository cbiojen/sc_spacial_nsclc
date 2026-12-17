"""
Step A1 (repo: 01_preprocessing_annotation/1_mergingAndQualityControl/run_merging_samples_and_QC.py
           + Functions/scRNA_functions.load10XSanger)

Read every E-MTAB-13526 sample, apply the original per-sample loader filters, merge (outer join),
QC filter, remove doublets with Scrublet, score cell cycle -> SC_OUT/A/10X_Lung_merged.h5ad (raw counts in X).

Sample IDs are parsed from file names: P<n>_T<k> (tumour), P<n>_B<k> (background), D<n>_<...> (healthy donor).
"""
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

import sc_config as C

ID_RE = re.compile(r"^(P|D)(\d+)_?([TBH]?)(\d*)")


def discover():
    """Return {sample_id: folder or (dir, prefix)} for flat '<id>-matrix.mtx.gz' files or A0 output folders."""
    found = {}
    for m in sorted(C.SC_RAW_DIR.glob("*-matrix.mtx.gz")):
        found[m.name[: -len("-matrix.mtx.gz")]] = ("flat", m.parent)
    for d in sorted(p for p in C.SC_RAW_DIR.iterdir() if p.is_dir()):
        if (d / "matrix.mtx.gz").exists():
            found[d.name] = ("dir", d)
    if not found:
        sys.exit(f"No 10x matrices in {C.SC_RAW_DIR}")
    return found


def parse(sample):
    m = ID_RE.match(sample)
    if not m:
        return None
    kind, n, t, k = m.groups()
    if kind == "D":
        return dict(patient=f"Donor {n}", environment="Healthy", sample=f"Healthy {k or 1}")
    env = {"T": "Tumour", "B": "Background"}.get(t)
    if env is None:
        return None
    return dict(patient=f"Patient {n}", environment=env, sample=f"{env} {k or 1}")


def read_one(sample, how, where):
    if how == "flat":
        tmp = C.SC_OUT / "A" / "mtx" / sample
        tmp.mkdir(parents=True, exist_ok=True)
        for kind in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"):
            link = tmp / kind
            if not link.exists():
                link.symlink_to((where / f"{sample}-{kind}").resolve())
        where = tmp
    a = sc.read_10x_mtx(where, var_names="gene_symbols", make_unique=True)
    if a.n_obs > C.RAW_BARCODE_WARN:
        sys.exit(f"{sample}: {a.n_obs} barcodes -> unfiltered matrix. Run A0_emptydrops.R first.")
    # load10XSanger filters
    sc.pp.filter_cells(a, min_genes=C.LOADER["min_genes"])
    sc.pp.filter_genes(a, min_cells=C.LOADER["min_cells"])
    a = a[np.asarray((a.X > 1).sum(1)).ravel() > C.LOADER["min_genes_gt1"]].copy()
    a.obs = a.obs.assign(sample_id=sample, **parse(sample))
    a.var = a.var[["gene_ids"]]
    return a


def scrublet(a):
    import scrublet as scr
    s = scr.Scrublet(a.X, expected_doublet_rate=C.SCRUBLET["expected_doublet_rate"])
    score, pred = s.scrub_doublets(min_counts=C.SCRUBLET["min_counts"], min_cells=C.SCRUBLET["min_cells"],
                                   min_gene_variability_pctl=C.SCRUBLET["min_gene_variability_pctl"],
                                   n_prin_comps=C.SCRUBLET["n_prin_comps"], verbose=False)
    return score, (pred if pred is not None else np.zeros(a.n_obs, bool))


def main():
    out_dir = C.SC_OUT / "A"
    out_dir.mkdir(parents=True, exist_ok=True)
    samples = {s: v for s, v in discover().items() if parse(s)}
    skipped = sorted(set(discover()) - set(samples))
    if skipped:
        print("WARNING unparsed sample names, skipped:", skipped, file=sys.stderr)
    print(f"{len(samples)} samples", file=sys.stderr)

    adatas = {s: read_one(s, *v) for s, v in samples.items()}
    merged = ad.concat(adatas, join="outer", fill_value=0, index_unique="-", merge="first")
    merged.X = sp.csr_matrix(merged.X)
    merged.obs["patient_sample"] = (merged.obs["patient"] + " " + merged.obs["sample"]).astype("category")
    merged.var["mt"] = merged.var_names.str.startswith("MT-")
    merged.var["rb"] = merged.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(merged, qc_vars=["mt", "rb"], percent_top=None, log1p=False, inplace=True)

    q = C.QC
    n0 = merged.n_obs
    keep = ((merged.obs["n_genes_by_counts"] >= q["min_genes"]) & (merged.obs["n_genes_by_counts"] <= q["max_genes"])
            & (merged.obs["total_counts"] >= q["min_counts"]) & (merged.obs["total_counts"] <= q["max_counts"])
            & (merged.obs["pct_counts_mt"] < q["max_pct_mt"]))
    merged = merged[keep].copy()
    sc.pp.filter_genes(merged, min_cells=q["gene_min_cells"])
    print(f"QC: {n0} -> {merged.n_obs} cells, {merged.n_vars} genes", file=sys.stderr)

    if C.SCRUBLET_PER_SAMPLE:
        score = np.zeros(merged.n_obs); pred = np.zeros(merged.n_obs, bool)
        for s in merged.obs["sample_id"].unique():
            idx = np.where(merged.obs["sample_id"] == s)[0]
            score[idx], pred[idx] = scrublet(merged[idx])
    else:
        score, pred = scrublet(merged)
    merged.obs["doublet_scores"] = score
    merged = merged[~pred.astype(bool)].copy()
    print(f"Scrublet removed {int(pred.sum())} cells -> {merged.n_obs}", file=sys.stderr)

    # batch = index of patient_sample (as in the original)
    merged.obs["patient_sample"] = merged.obs["patient_sample"].cat.remove_unused_categories()
    merged.obs["batch"] = merged.obs["patient_sample"].cat.codes.astype(str).astype("category")

    # cell cycle on normalised / scaled copy; counts stay in X
    tmp = merged.copy()
    sc.pp.normalize_total(tmp, target_sum=1e4); sc.pp.log1p(tmp); sc.pp.scale(tmp, max_value=10)
    genes = [g.strip() for g in open(Path(__file__).parent / "metadata" / "regev_lab_cell_cycle_genes.txt")]
    sc.tl.score_genes_cell_cycle(tmp, s_genes=genes[:43], g2m_genes=genes[43:])
    merged.obs[["S_score", "G2M_score", "phase"]] = tmp.obs[["S_score", "G2M_score", "phase"]]
    merged.obs["PHASE"] = np.where(merged.obs["phase"] == "G1", "G1", "G2M+S")
    del tmp

    summary = merged.obs.groupby("patient_sample", observed=True).agg(
        cells=("total_counts", "size"), median_genes=("n_genes_by_counts", "median"),
        median_umis=("total_counts", "median"))
    summary.to_csv(out_dir / "QC_summary_Lung.csv")
    merged.write(out_dir / "10X_Lung_merged.h5ad", compression="gzip")


if __name__ == "__main__":
    main()
