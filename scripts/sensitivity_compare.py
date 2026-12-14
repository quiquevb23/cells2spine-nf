#!/usr/bin/env python3
"""Compare two pipeline runs (e.g. all samples vs. without flagged samples).

Reads result files only (no heavy computation, safe on a login node) and writes
three CSVs for a supplementary table:

  edger_area_deg.csv        per contrast and area: hits (adj.P < alpha) in each run,
                            shared hits, Spearman correlation of logFC over all genes
                            tested in both runs, fraction of same-sign logFC among
                            genes significant in either run
  masigpro_expression.csv   per area: samples, tested genes, significant genes
                            (per contrast too) in each run, shared genes if a gene
                            list is found in the area folder
  masigpro_abundance_<m>.csv  per area: significant cell types in each run, shared
                            (m = rctd, cell2loc)

Usage:
  python3 scripts/sensitivity_compare.py \
      --full ../cells2spine-nf/results/full_main \
      --sens results/sensitivity_no_flagged \
      --out  results/sensitivity_tables

Requires pandas. Column names that cannot be recognised are printed, not guessed
silently, so check the console output.
"""
import argparse
import glob
import os
import sys

import pandas as pd

ALPHA = 0.05


def edger_block(full, sens, alpha):
    rows = []
    for cdir in sorted(glob.glob(os.path.join(sens, "contrasts", "*"))):
        contrast = os.path.basename(cdir)
        for f in sorted(glob.glob(os.path.join(cdir, "DEA_areas_good", "*", "DEA_*_pseudobulk.csv"))):
            area = os.path.basename(os.path.dirname(f))
            g = os.path.join(full, "contrasts", contrast, "DEA_areas_good", area,
                             f"DEA_{area}_pseudobulk.csv")
            if not os.path.isfile(g):
                rows.append({"contrast": contrast, "area": area, "note": "missing in full run"})
                continue
            s = pd.read_csv(f).set_index("gene")
            a = pd.read_csv(g).set_index("gene")
            sig_s = set(s.index[s["adj.P.Val"] < alpha])
            sig_f = set(a.index[a["adj.P.Val"] < alpha])
            j = a.join(s, lsuffix="_full", rsuffix="_sens", how="inner")
            either = j[(j["adj.P.Val_full"] < alpha) | (j["adj.P.Val_sens"] < alpha)]
            rho = j["logFC_full"].corr(j["logFC_sens"], method="spearman") if len(j) > 2 else float("nan")
            same = (((either["logFC_full"] > 0) == (either["logFC_sens"] > 0)).mean()
                    if len(either) else float("nan"))
            rows.append({
                "contrast": contrast, "area": area,
                "genes_tested_full": len(a), "genes_tested_sens": len(s),
                "hits_full": len(sig_f), "hits_sens": len(sig_s),
                "shared": len(sig_f & sig_s),
                "frac_sens_hits_in_full": round(len(sig_f & sig_s) / len(sig_s), 3) if sig_s else float("nan"),
                "spearman_logFC": round(rho, 3), "n_sig_either": len(either),
                "frac_same_sign": round(same, 3) if same == same else float("nan"),
            })
    return pd.DataFrame(rows)


def parse_per_contrast(text):
    out = {}
    if isinstance(text, str):
        for part in text.split(";"):
            if "=" in part:
                k, v = part.split("=", 1)
                out[k.strip()] = v.strip()
    return out


def sig_gene_sets(area_dir):
    """maSigPro writes one sig_pvalues_<contrast>.tsv per contrast; the gene id is the row index."""
    sets = {}
    for f in sorted(glob.glob(os.path.join(area_dir, "sig_pvalues_*.tsv"))):
        contrast = os.path.basename(f)[len("sig_pvalues_"):-len(".tsv")]
        try:
            df = pd.read_csv(f, sep="\t", index_col=0)
        except Exception as e:
            print(f"[expression] cannot read {f}: {e}", file=sys.stderr)
            continue
        sets[contrast] = set(df.index.astype(str))
    return sets


def expression_block(full, sens):
    fs = os.path.join(full, "timecourse", "masigpro_expression", "summary.tsv")
    ss = os.path.join(sens, "timecourse", "masigpro_expression", "summary.tsv")
    if not (os.path.isfile(fs) and os.path.isfile(ss)):
        print("[expression] summary.tsv missing in one run", file=sys.stderr)
        return pd.DataFrame()
    a = pd.read_csv(fs, sep="\t").set_index("area")
    b = pd.read_csv(ss, sep="\t").set_index("area")
    rows = []
    for area in b.index:
        if area not in a.index:
            continue
        pc_a, pc_b = parse_per_contrast(a.loc[area, "per_contrast"]), parse_per_contrast(b.loc[area, "per_contrast"])
        row = {
            "area": area,
            "n_samples_full": a.loc[area, "n_samples"], "n_samples_sens": b.loc[area, "n_samples"],
            "tested_full": a.loc[area, "n_tested"], "tested_sens": b.loc[area, "n_tested"],
            "sig_full": a.loc[area, "n_sig_any"], "sig_sens": b.loc[area, "n_sig_any"],
        }
        for k in sorted(set(pc_a) | set(pc_b)):
            row[f"{k}_full"] = pc_a.get(k, "")
            row[f"{k}_sens"] = pc_b.get(k, "")
        sets_f = sig_gene_sets(os.path.join(full, "timecourse", "masigpro_expression", area))
        sets_s = sig_gene_sets(os.path.join(sens, "timecourse", "masigpro_expression", area))
        union_f, union_s = set(), set()
        for k in sorted(set(sets_f) & set(sets_s)):
            gf, gs = sets_f[k], sets_s[k]
            union_f |= gf
            union_s |= gs
            row[f"{k}_shared"] = len(gf & gs)
            row[f"{k}_frac_sens_in_full"] = round(len(gf & gs) / len(gs), 3) if gs else float("nan")
            row[f"{k}_frac_full_in_sens"] = round(len(gf & gs) / len(gf), 3) if gf else float("nan")
        if union_f or union_s:
            row["any_shared"] = len(union_f & union_s)
            row["any_frac_sens_in_full"] = round(len(union_f & union_s) / len(union_s), 3) if union_s else float("nan")
            row["any_frac_full_in_sens"] = round(len(union_f & union_s) / len(union_f), 3) if union_f else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


FEATURE_NAMES = ["celltype", "cell_type", "cluster", "feature", "gene", "variable", "label"]


def abundance_block(full, sens, method):
    fs = os.path.join(full, "timecourse", "masigpro_abundance", method, "significant_all_areas.tsv")
    ss = os.path.join(sens, "timecourse", "masigpro_abundance", method, "significant_all_areas.tsv")
    if not (os.path.isfile(fs) and os.path.isfile(ss)):
        print(f"[abundance:{method}] significant_all_areas.tsv missing", file=sys.stderr)
        return pd.DataFrame()
    a, b = pd.read_csv(fs, sep="\t"), pd.read_csv(ss, sep="\t")
    print(f"[abundance:{method}] columns: {list(b.columns)}")
    lower = {c.lower(): c for c in b.columns}
    area_col = lower.get("area")
    feat_col = next((lower[n] for n in FEATURE_NAMES if n in lower), None)
    if area_col is None or feat_col is None:
        print(f"[abundance:{method}] could not identify area/feature columns; "
              "paste the columns above and the script will be adjusted", file=sys.stderr)
        return pd.DataFrame()
    rows = []
    for area in sorted(set(b[area_col]) | set(a[area_col])):
        fa = set(a.loc[a[area_col] == area, feat_col].astype(str))
        fb = set(b.loc[b[area_col] == area, feat_col].astype(str))
        rows.append({"area": area, "sig_full": len(fa), "sig_sens": len(fb),
                     "shared": len(fa & fb),
                     "only_full": ";".join(sorted(fa - fb)), "only_sens": ";".join(sorted(fb - fa))})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", required=True, help="results folder of the reference run")
    ap.add_argument("--sens", required=True, help="results folder of the sensitivity run")
    ap.add_argument("--out", required=True)
    ap.add_argument("--alpha", type=float, default=ALPHA)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    tabs = {"edger_area_deg.csv": edger_block(args.full, args.sens, args.alpha),
            "masigpro_expression.csv": expression_block(args.full, args.sens)}
    for m in ("rctd", "cell2loc"):
        tabs[f"masigpro_abundance_{m}.csv"] = abundance_block(args.full, args.sens, m)

    for name, df in tabs.items():
        if df.empty:
            print(f"\n== {name}: empty, not written")
            continue
        df.to_csv(os.path.join(args.out, name), index=False)
        print(f"\n== {name}")
        print(df.to_string(index=False))


if __name__ == "__main__":
    main()
