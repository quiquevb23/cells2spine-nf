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

Optional spot QC filter (all off by default; the SPATIAL_QC report shows what each would remove):
  --min_counts / --max_counts   keep spots with total UMI inside [min, max]
  --min_genes                   keep spots with at least this many detected genes
  --max_pct_mito                keep spots with at most this % mitochondrial UMIs (genes named mt-*)
  --mad N                       drop spots more than N MADs below the median log UMI / log genes, or
                                N MADs above the median % mito, computed per area class (gm / wm
                                for areas ending _gm / _wm, otherwise all spots together)
The QC metrics are computed on the full gene set and stored in obs (total_counts,
n_genes_by_counts, pct_counts_mt); removed spots per criterion go to <sample>/qc_filter_summary.tsv.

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
    p.add_argument("--min_counts", type=float, default=None)
    p.add_argument("--max_counts", type=float, default=None)
    p.add_argument("--min_genes", type=float, default=None)
    p.add_argument("--max_pct_mito", type=float, default=None)
    p.add_argument("--mad", type=float, default=None)
    p.add_argument("--out_dir", default=".")
    return p.parse_args()


def qc_filter(ad, a):
    """Compute spot QC metrics (stored in obs) and apply the optional filters. Returns (ad, summary rows)."""
    X = ad.layers["counts"]
    umi = np.asarray(X.sum(1)).ravel().astype(float)
    genes = np.asarray((X > 0).sum(1)).ravel().astype(float)
    mt = ad.var_names.str.lower().str.startswith("mt-")
    mtc = np.asarray(X[:, np.where(mt)[0]].sum(1)).ravel() if mt.any() else np.zeros(ad.n_obs)
    ad.obs["total_counts"], ad.obs["n_genes_by_counts"] = umi, genes
    ad.obs["pct_counts_mt"] = 100 * mtc / np.maximum(umi, 1)
    fail = {}
    if a.min_counts is not None: fail[f"umi<{a.min_counts:g}"] = umi < a.min_counts
    if a.max_counts is not None: fail[f"umi>{a.max_counts:g}"] = umi > a.max_counts
    if a.min_genes is not None: fail[f"genes<{a.min_genes:g}"] = genes < a.min_genes
    if a.max_pct_mito is not None: fail[f"pct_mt>{a.max_pct_mito:g}"] = ad.obs["pct_counts_mt"].values > a.max_pct_mito
    if a.mad is not None:
        areas = ad.obs[AREA_KEY].astype(str) if AREA_KEY in ad.obs else pd.Series("all", index=ad.obs_names)
        cls = areas.str.lower().map(lambda s: "gm" if s.endswith("_gm") else "wm" if s.endswith("_wm") else "all").values
        low_u, low_g, hi_m = np.zeros(ad.n_obs, bool), np.zeros(ad.n_obs, bool), np.zeros(ad.n_obs, bool)
        for c in np.unique(cls):
            m = cls == c
            for v, out, sign in ((np.log10(np.clip(umi, 1, None)), low_u, -1), (np.log10(np.clip(genes, 1, None)), low_g, -1),
                                 (ad.obs["pct_counts_mt"].values, hi_m, 1)):
                med = np.median(v[m]); mad = 1.4826 * np.median(np.abs(v[m] - med))
                out[m] = (v[m] > med + a.mad * mad) if sign > 0 else (v[m] < med - a.mad * mad)
        fail[f"mad{a.mad:g}_umi"], fail[f"mad{a.mad:g}_genes"], fail[f"mad{a.mad:g}_mito"] = low_u, low_g, hi_m
    if not fail:
        return ad, []
    any_fail = np.zeros(ad.n_obs, bool)
    rows = [{"sample": a.sample, "criterion": "spots_before", "n_removed": 0, "n_spots": ad.n_obs}]
    for k, v in fail.items():
        rows.append({"sample": a.sample, "criterion": k, "n_removed": int(v.sum()), "n_spots": ad.n_obs})
        any_fail |= v
    ad = ad[~any_fail].copy()
    rows.append({"sample": a.sample, "criterion": "removed_any", "n_removed": int(any_fail.sum()), "n_spots": ad.n_obs})
    if ad.n_obs == 0:
        raise SystemExit(f"{a.sample}: the QC filter removed every spot")
    return ad, rows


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

    ad, qc_rows = qc_filter(ad, a)
    if qc_rows:
        print(f"{a.sample}: QC filter removed {qc_rows[-1]['n_removed']} of {qc_rows[0]['n_spots']} spots "
              f"({ {r['criterion']: r['n_removed'] for r in qc_rows[1:-1]} })")
    ad.obs["sample"] = a.sample
    for c in ad.obs.columns:                      # h5ad cannot store mixed object columns
        if ad.obs[c].dtype == object:
            ad.obs[c] = ad.obs[c].astype(str)
    out = os.path.join(a.out_dir, a.sample, "outs", "matrices")
    os.makedirs(out, exist_ok=True)
    ad.write_h5ad(os.path.join(out, f"{a.sample}.h5ad"))
    if qc_rows:
        pd.DataFrame(qc_rows).to_csv(os.path.join(a.out_dir, a.sample, "qc_filter_summary.tsv"), sep="	", index=False)
    print(f"[OK] {a.sample}: {ad.n_obs} spots x {ad.n_vars} genes -> {out}/{a.sample}.h5ad")


if __name__ == "__main__":
    sys.exit(main())
