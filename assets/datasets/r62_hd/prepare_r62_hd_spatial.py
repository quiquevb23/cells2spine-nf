#!/usr/bin/env python3
"""
Build cells2spine-nf spatial inputs from GEO GSE285858 (Burns et al., Neuron 2025,
R6/2 Huntington's disease mouse brain, Visium, P0 / 4wk / 12wk, NT vs R62).

GEO holds each Visium sample as flat files (MEX matrix, tissue positions, scale factors,
images) instead of a Space Ranger outs/ folder, so this script rebuilds one h5ad per sample:
    <out_dir>/spatial/<sample>/outs/matrices/<sample>.h5ad
with X = layers['counts'] = raw integer counts (in-tissue spots only), obsm['spatial'] =
full-resolution pixel coordinates (x = column, y = row) and uns['spatial'][<sample>] with the
images and scale factors. It also writes the samplesheet:
    <out_dir>/samplesheet_r62_hd.csv   (sample, condition, time, group, h5ad)
group = genotype (NT, R62); time in weeks (0 = P0); condition = <genotype>_<timepoint>.
No shared baseline group: each genotype is its own series (leave baseline_group empty).

Run inside the cell2loc image, e.g.
    singularity exec <cells2spine-cell2loc img> python3 prepare_r62_hd_spatial.py \
        --geo_dir /storage/gge/Quique/Cells2SpineData/r62_hd/spatial \
        --out_dir /storage/gge/Quique/Cells2SpineData/r62_hd/prepared
    (add --check to only verify that all expected files exist)
"""
import argparse
import glob
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

# GSM -> (timepoint label, weeks, genotype, replicate); order as listed on GEO
SAMPLES = {}
_rows = [("P0", 0, "NT", 2), ("P0", 0, "R62", 2), ("4wk", 4, "NT", 3), ("4wk", 4, "R62", 3),
         ("12wk", 12, "NT", 3), ("12wk", 12, "R62", 3)]
_gsm = 8711459
for tp, wk, geno, n in _rows:
    for rep in range(1, n + 1):
        SAMPLES[f"GSM{_gsm}"] = (tp, wk, geno, rep)
        _gsm += 1


def pick(geo_dir, gsm, suffix):
    hits = glob.glob(os.path.join(geo_dir, f"{gsm}_*{suffix}"))
    if len(hits) != 1:
        raise SystemExit(f"{gsm}: expected exactly one file *{suffix} in {geo_dir}, found {hits}")
    return hits[0]


def read_positions(path):
    df = pd.read_csv(path, header=None)
    if str(df.iloc[0, 0]).lower() == "barcode":          # newer Space Ranger writes a header
        df = pd.read_csv(path)
    df = df.iloc[:, :6]
    df.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    for c in df.columns[1:]:
        df[c] = pd.to_numeric(df[c])
    return df.set_index("barcode")


def read_image(path):
    from matplotlib.image import imread
    with gzip.open(path, "rb") as fh:
        return imread(fh, format="png")


def build(geo_dir, gsm, sample):
    import anndata as ad
    X = scipy.io.mmread(pick(geo_dir, gsm, "_matrix.mtx.gz")).tocsr().T.tocsr()   # spots x genes
    bc = pd.read_csv(pick(geo_dir, gsm, "_barcodes.tsv.gz"), header=None)[0].astype(str).values
    feat = pd.read_csv(pick(geo_dir, gsm, "_features.tsv.gz"), header=None, sep="\t")
    if X.shape != (len(bc), len(feat)):
        raise SystemExit(f"{sample}: matrix {X.shape} does not match {len(bc)} barcodes x {len(feat)} genes")
    pos = read_positions(pick(geo_dir, gsm, "_tissue_positions_list.csv.gz"))
    keep = np.array([b in pos.index and pos.loc[b, "in_tissue"] == 1 for b in bc])
    X, bc = X[keep], bc[keep]
    pos = pos.loc[bc]

    A = ad.AnnData(X.astype(np.float32))
    A.obs_names = pd.Index(bc)
    names = feat[1] if feat.shape[1] > 1 else feat[0]
    A.var_names = pd.Index(names.astype(str).values)          # plain index (the column is named 1)
    A.var["gene_ids"] = feat[0].astype(str).values
    A.var_names_make_unique()
    A.layers["counts"] = A.X.copy()
    A.obs["in_tissue"] = pos["in_tissue"].astype(int).values
    A.obs["array_row"] = pos["array_row"].astype(int).values
    A.obs["array_col"] = pos["array_col"].astype(int).values
    A.obsm["spatial"] = np.c_[pos["pxl_col"].values, pos["pxl_row"].values].astype(float)

    with gzip.open(pick(geo_dir, gsm, "_scalefactors_json.json.gz"), "rt") as fh:
        sf = json.load(fh)
    A.uns["spatial"] = {sample: {"images": {"hires": read_image(pick(geo_dir, gsm, "_tissue_hires_image.png.gz")),
                                            "lowres": read_image(pick(geo_dir, gsm, "_tissue_lowres_image.png.gz"))},
                                 "scalefactors": sf}}
    if not np.allclose(A.X.data, np.round(A.X.data)):
        raise SystemExit(f"{sample}: counts are not integers")
    return A


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geo_dir", required=True, help="dir with the extracted GSE285858_RAW files")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--check", action="store_true", help="only verify the expected files exist")
    a = ap.parse_args()

    rows = []
    for gsm, (tp, wk, geno, rep) in SAMPLES.items():
        # GEO file names carry the mouse id, capture area, timepoint and genotype, e.g.
        # GSM8711468_1-6_D1_4wk_R62_matrix.mtx.gz or GSM8711459_1-p0-1_A1_NT_matrix.mtx.gz;
        # check them against the assumed GSM order and use the mouse id in the sample name
        # (the same mice are in the snRNA-seq reference, sample column there)
        mx = os.path.basename(pick(a.geo_dir, gsm, "_matrix.mtx.gz"))
        tok = mx[: -len("_matrix.mtx.gz")].split("_")
        mouse = tok[1]
        f_geno = tok[-1]
        f_tp = "P0" if "p0" in mouse.lower() else tok[-2]
        if f_geno != geno or f_tp != tp:
            raise SystemExit(f"{gsm}: file says {f_tp} {f_geno}, expected {tp} {geno} ({mx})")
        sample = f"{geno}_{tp}_{mouse}"
        for suf in ("_matrix.mtx.gz", "_barcodes.tsv.gz", "_features.tsv.gz", "_tissue_positions_list.csv.gz",
                    "_scalefactors_json.json.gz", "_tissue_hires_image.png.gz", "_tissue_lowres_image.png.gz"):
            pick(a.geo_dir, gsm, suf)
        if a.check:
            print(f"ok  {gsm}  {sample}")
            continue
        A = build(a.geo_dir, gsm, sample)
        d = os.path.join(a.out_dir, "spatial", sample, "outs", "matrices")
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, f"{sample}.h5ad")
        A.write_h5ad(path)
        print(f"{sample}: {A.n_obs} in-tissue spots, {A.n_vars} genes -> {path}", flush=True)
        rows.append({"sample": sample, "condition": f"{geno}_{tp}", "time": wk, "group": geno,
                     "h5ad": os.path.abspath(path), "mouse": mouse})
    if not a.check:
        sheet = os.path.join(a.out_dir, "samplesheet_r62_hd.csv")
        pd.DataFrame(rows).to_csv(sheet, index=False)
        print("samplesheet:", sheet)


if __name__ == "__main__":
    sys.exit(main())
