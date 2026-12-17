"""
Step B5 (repo: 04_cell2cell_interaction/CellPhoneDB/data_creation*.py + run_CellPhoneDB.py)

    python B5_cellphonedb.py prepare     # inputs for Tumour, Background, Healthy, LUAD, LUSC
    python B5_cellphonedb.py run         # CellPhoneDB v5 Python API, if installed (else prints the v2 CLI commands)
    python B5_cellphonedb.py collect     # -> *_filtered_pairs.csv that cellphoneDB_data_and_figures.R reads

Inputs follow the original: drop '(to remove)' labels, CP10k normalisation (no log), then keep a random
50% of cells within every patient_sample x cell type (scanpy subsample, random_state=0).

Fixes: data_creation.py referenced lung_config["Cancer_type"], which config.py never defined, and
run_data_creation.py passed a --stratified flag the parser doesn't accept. Patient -> LUAD/LUSC now
comes from sc_config.LUAD / LUSC (the lists the other scripts use).

RECONSTRUCTED: no script in the repo turns CellPhoneDB output into "*_filtered_pairs.csv".
'collect' keeps every (interacting_pair, cell pair) with a value in significant_means (p < 0.05),
giving the two columns the R script uses: L.R.pair ("LIGAND_RECEPTOR") and Cell.group ("cellA|cellB").
Check your counts against the paper's numbers before relying on them.
"""
import argparse
import glob
import subprocess
import sys

import numpy as np
import pandas as pd
import scanpy as sc

import sc_config as C
from sc_lib import load_annotated, counts_matrix

GROUPS = {"Tumour": ("Tumour", None), "Background": ("Healthy_Background", "Background"),
          "Healthy": ("Healthy_Background", "Healthy"), "LUAD": ("Tumour", "LUAD"), "LUSC": ("Tumour", "LUSC")}


def cpdb_dir(*p):
    return C.out(C.CPDB_DIR, "inputs", *p)


def stratified(a):
    parts = []
    for (_, _), idx in a.obs.groupby(["patient_sample", "celltype"], observed=True).indices.items():
        sub = a[idx].copy()
        sc.pp.subsample(sub, fraction=C.CPDB["subsample_fraction"], random_state=0)
        parts.append(sub)
    return sc.concat(parts)


def prepare():
    cache = {}
    for grp, (obj, sel) in GROUPS.items():
        if obj not in cache:
            a = load_annotated(obj)
            a.X = counts_matrix(a).astype(np.float32)
            sc.pp.normalize_total(a, target_sum=1e4)
            cache = {obj: a}
        a = cache[obj]
        if sel in ("Background", "Healthy"):
            env = a.obs["environment"].astype(str) if "environment" in a.obs else a.obs["sample"].astype(str).str.split().str[0]
            sub = a[env.str.startswith(sel).values]
        elif sel == "LUAD":
            sub = a[a.obs["patient"].isin(C.LUAD).values]
        elif sel == "LUSC":
            sub = a[a.obs["patient"].isin(C.LUSC).values]
        else:
            sub = a
        sub = stratified(sub)
        sub.obs[["celltype"]].rename(columns={"celltype": "cell_type"}).rename_axis("Cell").to_csv(
            cpdb_dir(f"{grp}_meta_original_stratified50.txt"), sep="\t")
        sc.AnnData(sub.X, obs=pd.DataFrame(index=sub.obs_names), var=pd.DataFrame(index=sub.var_names)).write(
            cpdb_dir(f"{grp}_counts_original_stratified50.h5ad"))
        print(f"{grp}: {sub.n_obs} cells, {sub.obs['celltype'].nunique()} cell types", file=sys.stderr)


def run(db):
    try:
        from cellphonedb.src.core.methods import cpdb_statistical_analysis_method
    except ImportError:
        cpdb_statistical_analysis_method = None
    for grp in GROUPS:
        meta, counts = cpdb_dir(f"{grp}_meta_original_stratified50.txt"), cpdb_dir(f"{grp}_counts_original_stratified50.h5ad")
        out = C.out(C.CPDB_DIR, "raw", grp, "x").parent
        if cpdb_statistical_analysis_method and db:
            cpdb_statistical_analysis_method.call(
                cpdb_file_path=db, meta_file_path=str(meta), counts_file_path=str(counts), counts_data="hgnc_symbol",
                threshold=C.CPDB["threshold"], iterations=C.CPDB["iterations"], debug_seed=C.CPDB["seed"],
                output_path=str(out), threads=8)
        else:
            print(f"# {grp} (CellPhoneDB v2 CLI as in the original; v2 needs a text counts matrix, genes x cells):\n"
                  f"cellphonedb method statistical_analysis {meta} <counts.txt> --project-name={grp} "
                  f"--output-path={out.parent} --threads=64 --threshold={C.CPDB['threshold']} "
                  f"--debug-seed={C.CPDB['seed']} --counts-data=gene_name")


def collect():
    names = {"Tumour": "Tumour_CellPhoneDB_original_stratified50_filtered_pairs.csv",
             "Background": "Background_CellPhoneDB_original_stratified50_filtered_pairs.csv",
             "Healthy": "Healthy_CellPhoneDB_original_stratified50_filtered_pairs.csv",
             "LUAD": "LUAD_filtered_pairs.csv", "LUSC": "LUSC_filtered_pairs.csv"}
    for grp, fname in names.items():
        hits = sorted(glob.glob(str(C.RES / C.CPDB_DIR / "raw" / grp / "*significant_means*.txt")))
        if not hits:
            print(f"{grp}: no significant_means file yet", file=sys.stderr); continue
        sm = pd.read_csv(hits[-1], sep="\t")
        pair_cols = [c for c in sm.columns if "|" in c]
        long = sm.melt(id_vars=["interacting_pair"], value_vars=pair_cols, var_name="Cell.group",
                       value_name="mean").dropna(subset=["mean"])
        long = long.rename(columns={"interacting_pair": "L.R.pair"})[["L.R.pair", "Cell.group", "mean"]]
        long.reset_index(drop=True).to_csv(C.out(C.CPDB_DIR, fname))
        print(f"{grp}: {len(long)} significant (L-R, cell pair) rows", file=sys.stderr)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("step", choices=["prepare", "run", "collect"])
    p.add_argument("--db", help="cellphonedb.zip for v5 (download with cellphonedb's db utilities)")
    a = p.parse_args()
    {"prepare": prepare, "run": lambda: run(a.db), "collect": collect}[a.step]()
