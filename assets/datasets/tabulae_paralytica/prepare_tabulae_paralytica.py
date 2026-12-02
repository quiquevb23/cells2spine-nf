#!/usr/bin/env python3
"""
Build cells2spine-nf inputs from GEO GSE234774 (Skinnider et al. 2024, Tabulae Paralytica).

Spatial (2D Visium, crush SCI): slides 105 / 106 / 078 = replicate (mouse) 1 / 2 / 3.
Every capture area (A-D = serial sections) holds three cord sections side by side:
one uninjured, one 7 days and one 2 months mouse. We split each capture area by
(group, replicate), so one pipeline sample = one mouse, one section:
    tp_<condition>_r<replicate>   (default section: capture area B)

snRNA-seq reference: the uninjured + crush 7d + crush 2m libraries of the time course,
with obs 'condition' matching the spatial conditions, obs 'sample' = library (cell2location
batch key) and obs 'celltype_l<k>' = layer<k> label, falling back to the coarser layer
where layer<k> is NA.

Outputs (under --out_dir):
    spatial/<sample>/outs/matrices/<sample>.h5ad     (spatial_input, glob "*.h5ad")
    single_cell/tabulae_paralytica_ref.h5ad          (single_cell_ref)
    single_cell/celltype_counts_l<k>.tsv             (to choose masked / manual cell types)

Run inside the cell2loc image (scanpy, pandas, scipy), e.g.
    singularity exec <cells2spine-cell2loc img> python3 prepare_tabulae_paralytica.py \
        --geo_dir <dir with GSE234774_* files and the extracted RAW tar> --out_dir <out>
"""
import argparse
import glob
import gzip
import json
import os
import re

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
from matplotlib.image import imread

SLIDE_REP = {"105": 1, "106": 2, "078": 3}
# GEO spatial 'group' -> (pipeline condition, time in days)
SPATIAL_COND = {"uninjured": ("uninjured", 0), "7days": ("crush_7d", 7), "2months": ("crush_2m", 60)}
# snRNA (experiment, label) -> pipeline condition
SC_COND = {("uninjured", "uninjured"): "uninjured",
           ("timecourse", "7d"): "crush_7d",
           ("timecourse", "2m"): "crush_2m"}


def clean_label(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_")


def open_maybe_gz(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def geo_file(d, name):
    """GEO supplementary file in dir d, gzipped or not (name given with .gz)."""
    for f in (name, name[:-3] if name.endswith(".gz") else name + ".gz"):
        if os.path.exists(os.path.join(d, f)):
            return os.path.join(d, f)
    raise SystemExit(f"missing {name} (or uncompressed) in {d}")


def read_lines(path):
    with open_maybe_gz(path) as fh:
        return [l.rstrip("\n").split("\t")[0] for l in fh]


def read_meta(path):
    # rnaseq_meta has row names (header one field short: pandas then uses them as the
    # index automatically); spatial_2d_meta has none. Index both by the 'barcode' column.
    m = pd.read_csv(path, sep="\t", low_memory=False)
    if "barcode" in m.columns:
        m = m.set_index("barcode", drop=False)
    return m


def mtx_header(path):
    with open_maybe_gz(path) as fh:
        for line in fh:
            if not line.startswith("%"):
                return [int(x) for x in line.split()]


def read_mtx_subset(path, n_features, keep_cells, chunksize=50_000_000):
    """Read a (gzipped) MatrixMarket file keeping only the cell indices in keep_cells
    (0-based, in the barcode file's order). Returns a cells x genes CSR matrix."""
    nrow, ncol, nnz = mtx_header(path)
    if nrow == n_features:
        gene_col, cell_col, n_cells = 0, 1, ncol
    elif ncol == n_features:
        gene_col, cell_col, n_cells = 1, 0, nrow
    else:
        raise SystemExit(f"{path}: dims {nrow}x{ncol} do not match {n_features} features")
    remap = np.full(n_cells, -1, dtype=np.int64)
    remap[np.asarray(keep_cells)] = np.arange(len(keep_cells))
    rows, cols, vals = [], [], []
    n_header = 0
    with open_maybe_gz(path) as fh:
        for line in fh:
            n_header += 1
            if not line.startswith("%"):
                break
    reader = pd.read_csv(path, sep=" ", header=None, skiprows=n_header, chunksize=chunksize,
                         dtype={0: np.int64, 1: np.int64, 2: np.float32}, compression="infer")
    seen = 0
    for chunk in reader:
        a = chunk.to_numpy()
        c = remap[a[:, cell_col].astype(np.int64) - 1]
        m = c >= 0
        rows.append(c[m]); cols.append(a[m, gene_col].astype(np.int64) - 1); vals.append(a[m, 2])
        seen += len(a)
        print(f"  read {seen:,} / {nnz:,} entries", flush=True)
    X = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(len(keep_cells), n_features))
    return X


def check_counts(X, what):
    v = X.data[:100_000] if sp.issparse(X) else np.asarray(X).ravel()[:100_000]
    if not np.allclose(v, np.round(v)):
        print(f"[WARN] {what}: values are not integers; cell2location expects raw counts")


def raw_file(raw_dir, capture_area, suffix):
    hits = glob.glob(os.path.join(raw_dir, f"GSM*_{capture_area}_{suffix}*"))
    if not hits:
        raise SystemExit(f"missing {capture_area}_{suffix} in {raw_dir}")
    return hits[0]


def build_spatial(geo, raw_dir, out_dir, section):
    p = lambda f: geo_file(geo, f"GSE234774_spatial_2d_{f}")
    features = read_lines(p("features.txt.gz"))
    barcodes = read_lines(p("barcodes.txt.gz"))
    meta = read_meta(p("meta.txt.gz"))
    missing = len(set(barcodes) - set(meta.index))
    if missing:
        raise SystemExit(f"spatial: {missing} barcodes not in the metadata")
    X = scipy.io.mmread(p("filtered_spatial_2d.mtx.gz")).tocsr()
    if X.shape == (len(features), len(barcodes)):
        X = X.T.tocsr()
    elif X.shape != (len(barcodes), len(features)):
        raise SystemExit(f"spatial matrix {X.shape} vs {len(barcodes)} barcodes x {len(features)} features")
    check_counts(X, "spatial")
    meta = meta.loc[barcodes]

    rows = []
    for slide, rep in SLIDE_REP.items():
        ca = f"{slide}_{section}"
        pos = pd.read_csv(raw_file(raw_dir, ca, "tissue_positions"), header=None,
                          names=["bc", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]).set_index("bc")
        with open_maybe_gz(raw_file(raw_dir, ca, "scalefactors_json")) as fh:
            scalef = json.load(fh)
        images = {}
        for res in ("hires", "lowres"):
            f = raw_file(raw_dir, ca, f"tissue_{res}_image")
            if f.endswith(".gz"):
                with gzip.open(f, "rb") as fh:
                    images[res] = imread(fh, format="png")
            else:
                images[res] = imread(f)

        for grp, (cond, time) in SPATIAL_COND.items():
            sel = np.where((meta["spot"] == ca).to_numpy() & (meta["group"] == grp).to_numpy())[0]
            if len(sel) == 0:
                print(f"[WARN] no spots for {ca} {grp}"); continue
            sample = f"tp_{cond}_r{rep}"
            ad = sc.AnnData(X=X[sel].copy(), obs=meta.iloc[sel][["slide", "spot", "group", "replicate", "sections"]].copy(),
                            var=pd.DataFrame(index=features))
            ad.var_names_make_unique()
            ad.obs_names = meta.index[sel]
            bc = [b.split("-", 1)[1] for b in ad.obs_names]          # "078_A-AAAC...-1" -> "AAAC...-1"
            xy = pos.loc[bc, ["pxl_col", "pxl_row"]].to_numpy(dtype=float)
            ad.obsm["spatial"] = xy
            ad.obs["array_row"] = pos.loc[bc, "array_row"].to_numpy()
            ad.obs["array_col"] = pos.loc[bc, "array_col"].to_numpy()
            ad.obs["sample"] = sample
            ad.obs["condition"] = cond
            ad.layers["counts"] = ad.X.copy()
            ad.uns["spatial"] = {sample: {"images": images, "scalefactors": scalef,
                                          "metadata": {"source": f"GSE234774 {ca}"}}}
            d = os.path.join(out_dir, "spatial", sample, "outs", "matrices")
            os.makedirs(d, exist_ok=True)
            ad.write_h5ad(os.path.join(d, f"{sample}.h5ad"))
            rows.append({"sample": sample, "condition": cond, "time": time,
                         "group": "uninjured" if cond == "uninjured" else "crush",
                         "capture_area": ca, "spots": ad.n_obs})
            print(f"[OK] {sample}: {ad.n_obs} spots from {ca}")
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, "spatial", "samples.tsv"), sep="\t", index=False)
    print(df.to_string(index=False))


def build_reference(geo, out_dir, level):
    p = lambda f: geo_file(geo, f"GSE234774_rnaseq_{f}")
    features = read_lines(p("features.txt.gz"))
    barcodes = read_lines(p("barcodes.txt.gz"))
    meta = read_meta(p("meta.txt.gz"))
    n_match = meta.index.isin(barcodes).sum()
    if n_match < 0.9 * len(barcodes):
        raise SystemExit(f"snRNA: only {n_match:,} of {len(barcodes):,} barcodes found in the metadata "
                         f"(index looks like {list(meta.index[:2])}, barcodes like {barcodes[:2]})")
    meta = meta.reindex(barcodes)
    key = list(zip(meta["experiment"].astype(str), meta["label"].astype(str)))
    cond = pd.Series([SC_COND.get(k) for k in key], index=meta.index)
    keep = np.where(cond.notna().to_numpy())[0]
    print(f"snRNA: keeping {len(keep):,} of {len(barcodes):,} nuclei "
          f"({cond.iloc[keep].value_counts().to_dict()})")

    X = read_mtx_subset(p("filtered_scRNA.mtx.gz"), len(features), keep)
    check_counts(X, "snRNA")
    obs = meta.iloc[keep].copy()
    obs["condition"] = cond.iloc[keep].to_numpy()
    obs["sample"] = obs["library"].astype(str)
    layers = [c for c in ["layer1", "layer2", "layer3", "layer4", "layer5"] if c in obs.columns]
    for k in range(1, len(layers) + 1):
        lab = pd.Series(pd.NA, index=obs.index, dtype="object")
        for c in layers[:k]:                     # deepest non-NA layer up to k
            v = obs[c].astype("object")
            lab = v.where(v.notna() & (v.astype(str) != "NA"), lab)
        # labels end up in command lines, comma-separated params and file names:
        # "Mature oligodendrocytes (MOL), ischemic" -> "Mature_oligodendrocytes_MOL_ischemic"
        obs[f"celltype_l{k}"] = lab.fillna("unassigned").astype(str).map(clean_label)
    ad = sc.AnnData(X=X, obs=obs, var=pd.DataFrame(index=features))
    ad.var_names_make_unique()
    for c in ad.obs.columns:
        if ad.obs[c].dtype == object:
            ad.obs[c] = ad.obs[c].astype(str)
    d = os.path.join(out_dir, "single_cell")
    os.makedirs(d, exist_ok=True)
    ad.write_h5ad(os.path.join(d, "tabulae_paralytica_ref.h5ad"))
    for k in range(1, len(layers) + 1):
        ct = pd.crosstab(ad.obs[f"celltype_l{k}"], ad.obs["condition"])
        ct.to_csv(os.path.join(d, f"celltype_counts_l{k}.tsv"), sep="\t")
    print(f"[OK] reference: {ad.n_obs:,} nuclei x {ad.n_vars:,} genes; suggested ref_label celltype_l{level}")
    print(pd.crosstab(ad.obs[f"celltype_l{level}"], ad.obs["condition"]).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--geo_dir", default=".", help="Dir with the GSE234774_* supplementary files (.gz or not)")
    ap.add_argument("--spatial_dir", default=None, help="Dir with GSE234774_spatial_2d_* (default: geo_dir)")
    ap.add_argument("--sc_dir", default=None, help="Dir with GSE234774_rnaseq_* (default: geo_dir)")
    ap.add_argument("--raw_dir", default=None, help="Dir with the extracted GSE234774_RAW.tar (default: geo_dir/RAW)")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--section", default="B", choices=list("ABCD"), help="Capture area (serial section) used per mouse")
    ap.add_argument("--level", type=int, default=3, help="Cell-type layer printed as the suggested ref_label")
    ap.add_argument("--skip_spatial", action="store_true")
    ap.add_argument("--skip_reference", action="store_true")
    a = ap.parse_args()
    raw = a.raw_dir or os.path.join(a.geo_dir, "RAW")
    if not a.skip_spatial:
        build_spatial(a.spatial_dir or a.geo_dir, raw, a.out_dir, a.section)
    if not a.skip_reference:
        build_reference(a.sc_dir or a.geo_dir, a.out_dir, a.level)
