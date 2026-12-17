"""
Step 00: turn the flat E-MTAB-13530 download into the folder layout scanpy expects,
and build the sample sheet that replaces the hard-coded Space Ranger ID lists.

data/P10_T1-filtered_feature_bc_matrix.h5  ->  visium/P10_T1/filtered_feature_bc_matrix.h5
data/P10_T1-spatial.tar                    ->  visium/P10_T1/spatial/{tissue_positions*.csv, scalefactors_json.json, *.png}

Sample IDs: P<patient>_T<n> tumour, P<patient>_B<n> background, D<donor>_<n> healthy donor.
"""
import re
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

import pandas as pd

import config as C

ID_RE = re.compile(r"^(?:(P\d+)_([TB])\d+|(D\d+)_\d+)$")


def parse_id(sample):
    m = ID_RE.match(sample)
    if not m:
        return None
    if m.group(1):
        pid, t = m.group(1), m.group(2)
        env = "Tumour" if t == "T" else "Background"
        label = C.PATIENT_LABEL[pid] if env == "Tumour" else "Background"
        return dict(sample=sample, Patient_number=f"Patient {pid[1:]}", environment=env,
                    Label=label, Broad_type=C.PATIENT_LABEL[pid])
    did = m.group(3)
    return dict(sample=sample, Patient_number=f"Donor {did[1:]}", environment="Healthy",
                Label="Healthy", Broad_type="Healthy")


def safe_extract(tar_path, dest):
    with tarfile.open(tar_path) as tf:
        for m in tf.getmembers():
            target = (dest / m.name).resolve()
            if not str(target).startswith(str(dest.resolve())) or m.issym() or m.islnk():
                sys.exit(f"Refusing suspicious tar member {m.name} in {tar_path}")
        tf.extractall(dest)


def unpack_spatial(tar_path, out_spatial):
    if out_spatial.exists() and any(out_spatial.glob("tissue_positions*")):
        return
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        safe_extract(tar_path, tmp)
        pos = list(tmp.rglob("tissue_positions*.csv"))
        if not pos:
            sys.exit(f"No tissue_positions*.csv inside {tar_path}")
        src = pos[0].parent
        out_spatial.parent.mkdir(parents=True, exist_ok=True)
        if out_spatial.exists():
            shutil.rmtree(out_spatial)
        shutil.copytree(src, out_spatial)


def spaceranger_map():
    """Optional: map P10_T1 -> spaceranger110_count_..._LNGsp..., via the SDRF.
    Only needed to compare your per-section numbers with the repo's shipped tables."""
    if not C.SDRF.exists():
        return {}
    sdrf = pd.read_csv(C.SDRF, sep="\t", dtype=str).fillna("")
    out = {}
    for _, row in sdrf.iterrows():
        text = " ".join(row.values)
        lng = re.search(r"LNGsp\d+", text)
        sid = re.search(r"\b(P\d+_[TB]\d+|D\d+_\d+)\b", text)
        if lng and sid:
            out.setdefault(sid.group(1), lng.group(0))
    return out


def main():
    h5s = sorted(C.RAW_DIR.glob("*-filtered_feature_bc_matrix.h5"))
    if not h5s:
        sys.exit(f"No *-filtered_feature_bc_matrix.h5 in {C.RAW_DIR}")
    rows = []
    for h5 in h5s:
        sample = h5.name.replace("-filtered_feature_bc_matrix.h5", "")
        info = parse_id(sample)
        if info is None:
            print(f"skip unrecognised file {h5.name}", file=sys.stderr)
            continue
        tar = C.RAW_DIR / f"{sample}-spatial.tar"
        if not tar.exists():
            sys.exit(f"Missing {tar.name}")
        d = C.VISIUM_DIR / sample
        d.mkdir(parents=True, exist_ok=True)
        dst = d / "filtered_feature_bc_matrix.h5"
        if not dst.exists():
            shutil.copy2(h5, dst)
        unpack_spatial(tar, d / "spatial")
        rows.append(info)

    sheet = pd.DataFrame(rows)
    lng = spaceranger_map()
    repo_meta = Path(__file__).with_name("repo_spatial_metadata.csv")
    if lng and repo_meta.exists():
        full = pd.read_csv(repo_meta)
        full["LNG"] = full["SpaceRanger"].str.extract(r"(LNGsp\d+)")
        to_full = dict(zip(full["LNG"], full["SpaceRanger"]))
        sheet["spaceranger_id"] = sheet["sample"].map(lng).map(to_full)
    C.OUT_DIR.mkdir(parents=True, exist_ok=True)
    sheet.to_csv(C.OUT_DIR / "sample_sheet.csv", index=False)

    counts = sheet.groupby("environment").size().to_dict()
    print(sheet.to_string(index=False))
    print("\nsections per environment:", counts)
    expected = {"Tumour": 20, "Background": 16, "Healthy": 4}
    if counts != expected:
        print(f"WARNING: expected {expected} (paper: 20 tumour, 16 background, 4 healthy)", file=sys.stderr)


if __name__ == "__main__":
    main()
