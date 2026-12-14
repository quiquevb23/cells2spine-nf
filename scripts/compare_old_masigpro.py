#!/usr/bin/env python3
"""Compare earlier stand-alone maSigPro results with the pipeline's maSigPro expression step.

Old results (MaSigPro_manual_delineation_caudal.R) per area folder roi_<area>/:
  output_sig_pvalues_bPACvsSCI_<area>.txt   significant genes of the bPACvsSCI contrast
  initial_filtered_genes_<area>.txt         genes that were tested (after filterByExpr
                                            and restriction to the pathway gene lists)
Pipeline results per area folder <area>/ (timecourse/masigpro_expression):
  sig_pvalues_bPACvsSCI.tsv, tested_genes.txt

The old script only saved the bPACvsSCI contrast, so only that contrast is compared.
Because the old run tested a pathway-restricted gene set, the pipeline hits are also
reported restricted to the genes the old run tested.

Usage:
  python3 scripts/compare_old_masigpro.py \
      --old  "C:/Users/quiqu/OneDrive/Escriptori/Full_Exp/MaSigPro_areas_caudal" \
      --new  "C:/Users/quiqu/OneDrive/Escriptori/Full_Exp/pipeline_masigpro_full" \
      --out  masigpro_old_vs_pipeline.csv
"""
import argparse
import csv
import math
import os

AREAS = ["Dorsal_gm", "Medial_gm", "Ventral_gm"]
CONTRAST = "bPACvsSCI"


def read_sig(path):
    """Return {gene: first value column as float}. The gene is the row name (first field)."""
    with open(path, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        out = {}
        for r in rd:
            if not r:
                continue
            vals = r[1:] if len(r) == len(header) + 1 else r[1:]
            try:
                out[r[0]] = float(vals[0])
            except (ValueError, IndexError):
                out[r[0]] = float("nan")
    return out


def read_genes(path):
    with open(path) as fh:
        return set(t for t in fh.read().replace("\t", "\n").split() if t)


def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    rk = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            rk[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return rk


def spearman(x, y):
    rx, ry = ranks(x), ranks(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else float("nan")


def r3(x):
    return round(x, 3) if x == x else x


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True, help="folder with roi_<area>/ subfolders")
    ap.add_argument("--new", required=True, help="folder with <area>/ subfolders of the pipeline run")
    ap.add_argument("--out", default="masigpro_old_vs_pipeline.csv")
    ap.add_argument("--contrast", default=CONTRAST)
    a = ap.parse_args()

    rows = []
    for area in AREAS:
        od = os.path.join(a.old, f"roi_{area}")
        nd = os.path.join(a.new, area)
        old_sig = read_sig(os.path.join(od, f"output_sig_pvalues_{a.contrast}_{area}.txt"))
        old_tested = read_genes(os.path.join(od, f"initial_filtered_genes_{area}.txt"))
        new_sig = read_sig(os.path.join(nd, f"sig_pvalues_{a.contrast}.tsv"))
        new_tested = read_genes(os.path.join(nd, "tested_genes.txt"))

        so, sn = set(old_sig), set(new_sig)
        common_tested = old_tested & new_tested
        sn_r, so_r = sn & old_tested, so & new_tested   # restricted to what the other run tested
        both = so & sn
        union_r = (so | sn) & common_tested
        row = {
            "area": area,
            "tested_old": len(old_tested), "tested_new": len(new_tested), "tested_both": len(common_tested),
            "sig_old": len(so), "sig_new": len(sn), "shared": len(both),
            "sig_new_within_old_tested": len(sn_r), "sig_old_within_new_tested": len(so_r),
            "frac_old_found_in_new": r3(len(both) / len(so)) if so else float("nan"),
            "frac_new_in_old_universe_found_in_old": r3(len(both) / len(sn_r)) if sn_r else float("nan"),
            "jaccard_restricted": r3(len(both) / len(union_r)) if union_r else float("nan"),
        }
        if len(both) > 2:
            g = sorted(both)
            row["spearman_-log10p_shared"] = r3(spearman(
                [-math.log10(max(old_sig[x], 1e-300)) for x in g],
                [-math.log10(max(new_sig[x], 1e-300)) for x in g]))
        rows.append(row)

    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    for k in keys:
        print(f"{k:42s}" + "  ".join(f"{str(r.get(k, '')):>12s}" for r in rows))
    print(f"\nwritten: {a.out}")


if __name__ == "__main__":
    main()
