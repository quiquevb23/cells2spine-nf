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
import re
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


BARCODE_CORE = re.compile(r"([ACGTN]{10,}-\d+)$")


def match_barcodes(area, spots, sample):
    """Align delineation barcodes to the spot names. Exact match first; otherwise match on the
    10x barcode at the end of the name, so prefixes added by other tools (e.g. 'slice_1_') or by
    concatenation in scanpy/Seurat do not matter. Returns the area per spot name (NaN if unlisted)."""
    exact = area.reindex(spots)
    if exact.notna().sum() >= 0.5 * len(area):
        return exact, "exact"
    def core(names):
        return pd.Series([m.group(1) if (m := BARCODE_CORE.search(str(n))) else None for n in names], index=names)
    a_core, s_core = core(area.index), core(spots)
    for what, c in (("delineation", a_core), ("spot", s_core)):
        if c.isna().any():
            return exact, "exact"                     # not all names end in a 10x barcode: no fallback
        if c.duplicated().any():
            raise SystemExit(f"{sample}: {what} names repeat the same 10x barcode with different prefixes "
                             f"(e.g. {list(c[c.duplicated(keep=False)].index[:2])}); one sample per file")
    by_core = pd.Series(area.values, index=a_core.values)
    return pd.Series(by_core.reindex(s_core.values).values, index=spots), "10x barcode (prefixes ignored)"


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
        per_spot, how = match_barcodes(area, ad.obs_names, a.sample)
        hit = per_spot.notna()
        if hit.sum() < 0.5 * len(area):
            raise SystemExit(
                f"{a.sample}: only {int(hit.sum())} of {len(area)} delineation barcodes are spots of this sample "
                f"(delineation: {list(area.index[:2])}, spots: {list(ad.obs_names[:2])})")
        ad = ad[hit.values].copy()
        ad.obs[AREA_KEY] = per_spot[hit].astype(str).values
        print(f"{a.sample}: delineation matched {int(hit.sum())} of {len(area)} listed spots ({how}); "
              f"kept {ad.n_obs} of {n_in} spots; areas {ad.obs[AREA_KEY].value_counts().to_dict()}")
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
