#!/usr/bin/env python3
"""
PREPARE_SPATIAL: one spatial sample -> <out_dir>/<sample>/outs/matrices/<sample>.h5ad,
the layout every downstream step reads.

Input (exactly one):
  --spaceranger_dir  Space Ranger `outs/` directory (filtered_feature_bc_matrix.h5 + spatial/)
  --h5ad             an AnnData with raw counts (layers['counts'] or X) and spot coordinates

Optional regions:
  --delineation      CSV with one row per spot: barcode, area (e.g. a Loupe Browser export).
                     Only the listed spots are kept (crop) and the area goes to
                     obs['manual_delineation'].
  --obs_key          (h5ad input) obs column that already holds the areas; copied to
                     obs['manual_delineation']. Ignored when --delineation is given.
Without either, all tissue spots are kept and analysed as whole tissue.

Output: X = layers['counts'] = raw integer counts, obsm['spatial'] (full-res pixels),
uns['spatial'][<sample>] (images + scalefactors) when available.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import scanpy as sc

from ref_counts import use_raw_counts   # bin/ref_counts.py: counts location + integer check

AREA_KEY = "manual_delineation"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--spaceranger_dir")
    src.add_argument("--h5ad")
    p.add_argument("--delineation", default=None)
    p.add_argument("--obs_key", default=None)
    p.add_argument("--out_dir", default=".")
    return p.parse_args()


def read_spaceranger(outs, sample):
    outs = outs.rstrip("/")
    if os.path.isdir(os.path.join(outs, "outs")):      # tolerate the sample dir instead of outs/
        outs = os.path.join(outs, "outs")
    h5 = os.path.join(outs, "filtered_feature_bc_matrix.h5")
    if not os.path.exists(h5):
        raise SystemExit(f"{sample}: {h5} not found (expected a Space Ranger outs/ directory)")
    spatial = os.path.join(outs, "spatial")
    if not any(os.path.exists(os.path.join(spatial, f))
               for f in ("tissue_positions.csv", "tissue_positions_list.csv")):
        raise SystemExit(f"{sample}: no tissue_positions(.csv|_list.csv) in {spatial}")
    ad = sc.read_visium(outs, count_file="filtered_feature_bc_matrix.h5", library_id=sample)
    if "in_tissue" in ad.obs:
        ad = ad[ad.obs["in_tissue"].astype(int) == 1].copy()
    ad.obsm["spatial"] = np.asarray(ad.obsm["spatial"], dtype=float)
    return ad


def read_h5ad(path, sample):
    ad = sc.read_h5ad(path)
    has_xy = ("spatial" in ad.obsm or {"imagerow", "imagecol"} <= set(ad.obs.columns)
              or {"array_row", "array_col"} <= set(ad.obs.columns))
    if not has_xy:
        raise SystemExit(f"{sample}: {path} has no spot coordinates "
                         "(obsm['spatial'], obs imagerow/imagecol or obs array_row/array_col)")
    return ad


def read_delineation(path, sample):
    df = pd.read_csv(path, dtype=str)
    if df.shape[1] < 2:
        raise SystemExit(f"{sample}: delineation {path} needs two columns: barcode, area")
    lower = {c.lower(): c for c in df.columns}
    bc_col = lower.get("barcode", df.columns[0])
    area_col = [c for c in df.columns if c != bc_col][0]
    area = df.set_index(bc_col)[area_col].str.strip()
    area = area[area.notna() & (area != "")]
    if area.index.duplicated().any():
        raise SystemExit(f"{sample}: duplicated barcodes in {path}")
    return area


def main():
    a = parse_args()
    ad = read_spaceranger(a.spaceranger_dir, a.sample) if a.spaceranger_dir else read_h5ad(a.h5ad, a.sample)
    ad.var_names_make_unique()
    n_in = ad.n_obs

    # raw counts in X and layers['counts'], checked to be non-negative integers
    ad = use_raw_counts(ad, "counts" if "counts" in ad.layers else "X", label=f"{a.sample}: spatial counts in",
                        hint="give an h5ad whose layers['counts'] (or X) holds raw counts, or the Space Ranger outs/")

    if a.delineation:
        area = read_delineation(a.delineation, a.sample)
        hit = area.index.intersection(ad.obs_names)
        if len(hit) < 0.5 * len(area):
            raise SystemExit(
                f"{a.sample}: only {len(hit)} of {len(area)} delineation barcodes are spots of this sample "
                f"(delineation: {list(area.index[:2])}, spots: {list(ad.obs_names[:2])})")
        ad = ad[hit].copy()
        ad.obs[AREA_KEY] = area.reindex(ad.obs_names).astype(str).values
        print(f"{a.sample}: delineation kept {ad.n_obs} of {n_in} spots; areas "
              f"{ad.obs[AREA_KEY].value_counts().to_dict()}")
    elif a.obs_key:
        if a.obs_key not in ad.obs:
            raise SystemExit(f"{a.sample}: obs key '{a.obs_key}' not in {a.h5ad} (obs: {list(ad.obs.columns)})")
        ad.obs[AREA_KEY] = ad.obs[a.obs_key].astype(str).values
        print(f"{a.sample}: areas from obs['{a.obs_key}']: {ad.obs[AREA_KEY].value_counts().to_dict()}")
    else:
        print(f"{a.sample}: no delineation, whole tissue ({ad.n_obs} spots)")

    ad.obs["sample"] = a.sample
    for c in ad.obs.columns:                      # h5ad cannot store mixed object columns
        if ad.obs[c].dtype == object:
            ad.obs[c] = ad.obs[c].astype(str)
    out = os.path.join(a.out_dir, a.sample, "outs", "matrices")
    os.makedirs(out, exist_ok=True)
    ad.write_h5ad(os.path.join(out, f"{a.sample}.h5ad"))
    print(f"[OK] {a.sample}: {ad.n_obs} spots x {ad.n_vars} genes -> {out}/{a.sample}.h5ad")


if __name__ == "__main__":
    sys.exit(main())
