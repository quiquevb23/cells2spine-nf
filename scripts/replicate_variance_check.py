#!/usr/bin/env python3
"""Does going from 3 to 2 replicates per condition underestimate within-group variance?

Context: in the maSigPro sensitivity analysis the 12-sample runs return MORE significant
genes than the 15-sample run. One explanation is that variance estimated from 2 replicates
(1 degree of freedom) is skewed low for many genes, which makes tests anticonservative.
This script checks the variance estimates directly, without re-running maSigPro.

Input (all from a finished full run, no cluster jobs needed):
  <full>/timecourse/masigpro_expression/<area>/tmm_cpm.tsv   (gene x sample, TMM-CPM)
  the samplesheet of the full run (sample -> condition)

Per area it works on log2(CPM + 1). For every gene it computes the pooled
within-condition variance (df-weighted over conditions):
  * with all replicates of the full run (the reference), and
  * for every subset obtained by dropping one sample from each of `--n_drop` different
    conditions (like the random-subset control), plus, optionally, the real
    flagged-sample drop (`--flagged_sheet`).
For each subset it reports, over genes:
  median_ratio  median(var_subset / var_full)              (1 = unbiased in the middle)
  frac_below_half  share of genes with var_subset < 0.5 * var_full
  frac_above_2     share of genes with var_subset > 2 * var_full
A downward shift of median_ratio and an excess of frac_below_half relative to
frac_above_2 mean that small-n variance estimates are skewed low.

Usage:
  python3 scripts/replicate_variance_check.py \
      --full results/singleinput_full \
      --sheet assets/configs/samplesheet_l3_full.csv \
      --flagged_sheet assets/configs/samplesheet_l3_full_no_flagged.csv \
      --out results/replicate_variance
Needs numpy only.
"""
import argparse
import csv
import glob
import itertools
import os
import sys

import numpy as np


def read_sheet(path):
    with open(path, newline="") as fh:
        return {r["sample"]: r["condition"] for r in csv.DictReader(fh)}


def read_matrix(path):
    with open(path, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        genes, rows = [], []
        for r in rd:
            genes.append(r[0])
            rows.append([float(x) for x in r[1:]])
    cols = header[1:] if len(header) == len(rows[0]) + 1 else header
    return genes, cols, np.log2(np.array(rows) + 1.0)


def pooled_var(mat, cols, cond_of, keep):
    """df-weighted pooled within-condition variance per gene, using samples in `keep`."""
    idx = {}
    for s in keep:
        idx.setdefault(cond_of[s], []).append(cols.index(s))
    num = np.zeros(mat.shape[0])
    den = 0
    for ix in idx.values():
        if len(ix) < 2:
            continue
        num += mat[:, ix].var(axis=1, ddof=1) * (len(ix) - 1)
        den += len(ix) - 1
    return num / den, den


def summarise(v_sub, v_full):
    ok = v_full > 0
    r = v_sub[ok] / v_full[ok]
    return (float(np.median(r)), float(np.mean(r < 0.5)), float(np.mean(r > 2.0)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", required=True, help="results folder of the full run")
    ap.add_argument("--sheet", required=True, help="samplesheet of the full run")
    ap.add_argument("--flagged_sheet", help="samplesheet without the flagged samples")
    ap.add_argument("--n_drop", type=int, default=3,
                    help="number of conditions that lose one sample per subset (default 3)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cond_of = read_sheet(a.sheet)
    by_cond = {}
    for s, c in cond_of.items():
        by_cond.setdefault(c, []).append(s)
    conds = sorted(by_cond)
    flagged_kept = set(read_sheet(a.flagged_sheet)) if a.flagged_sheet else None

    base = os.path.join(a.full, "timecourse", "masigpro_expression")
    areas = sorted(os.path.basename(p) for p in glob.glob(os.path.join(base, "*"))
                   if os.path.isfile(os.path.join(p, "tmm_cpm.tsv")))
    if not areas:
        sys.exit(f"no <area>/tmm_cpm.tsv under {base}")

    os.makedirs(a.out, exist_ok=True)
    rows = []
    for area in areas:
        genes, cols, mat = read_matrix(os.path.join(base, area, "tmm_cpm.tsv"))
        samples = [s for s in cols if s in cond_of]
        missing = [s for s in cols if s not in cond_of]
        if missing:
            print(f"[{area}] columns not in the samplesheet, ignored: {missing}", file=sys.stderr)
        v_full, df_full = pooled_var(mat, cols, cond_of, samples)
        print(f"[{area}] {len(genes)} genes, {len(samples)} samples, pooled df {df_full}")

        subsets = []
        for cs in itertools.combinations(conds, a.n_drop):
            pools = [[s for s in by_cond[c] if s in samples] for c in cs]
            if any(len(p) < 3 for p in pools):
                continue          # must keep >= 2 replicates, like the real drop
            for pick in itertools.product(*pools):
                keep = [s for s in samples if s not in pick]
                subsets.append(keep)
        meds, lows, highs = [], [], []
        for keep in subsets:
            v, _ = pooled_var(mat, cols, cond_of, keep)
            m, lo, hi = summarise(v, v_full)
            meds.append(m)
            lows.append(lo)
            highs.append(hi)
        rows.append([area, "random_one_per_condition", len(subsets),
                     np.mean(meds), np.min(meds), np.max(meds),
                     np.mean(lows), np.mean(highs)])
        if flagged_kept is not None:
            keep = [s for s in samples if s in flagged_kept]
            v, df_s = pooled_var(mat, cols, cond_of, keep)
            m, lo, hi = summarise(v, v_full)
            rows.append([area, f"flagged_dropped(df={df_s})", 1, m, m, m, lo, hi])

    hdr = ["area", "subset", "n_subsets", "median_ratio_mean", "median_ratio_min",
           "median_ratio_max", "frac_below_half", "frac_above_2"]
    out = os.path.join(a.out, "replicate_variance.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        for r in rows:
            w.writerow([r[0], r[1], r[2]] + [f"{x:.3f}" for x in r[3:]])
    print("\n" + "\t".join(hdr))
    for r in rows:
        print("\t".join([str(r[0]), str(r[1]), str(r[2])] + [f"{x:.3f}" for x in r[3:]]))
    print(f"\nwritten {out}")


if __name__ == "__main__":
    main()
