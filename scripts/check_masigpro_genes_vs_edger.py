#!/usr/bin/env python3
"""Independent support for a maSigPro gene list from the pipeline's edgeR pairwise contrasts.

For every area and every contrast (results/<outdir>/contrasts/<contrast>/DEA_areas_good/<area>/
DEA_<area>_pseudobulk.csv: gene, logFC, logCPM, PValue, adj.P.Val) it reports, for the genes of
the maSigPro list versus all genes of the tested universe:
  - share with raw p < 0.05 (the universe share is the baseline; a list with real support is
    clearly above it),
  - number with adj.P.Val < 0.05,
  - share whose logFC has the same sign as the median logFC of the list (direction coherence).
It also gives the number of list genes supported by at least one contrast (FDR < 0.05).

The maSigPro lists are the old stand-alone outputs, one folder per area:
  <genes_dir>/roi_<area>/output_sig_pvalues_bPACvsSCI_<area>.txt   (first column = gene)
  <genes_dir>/roi_<area>/initial_filtered_genes_<area>.txt         (tab separated universe; optional)

Usage (HPC, any node; standard library only):
  python3 scripts/check_masigpro_genes_vs_edger.py \
      --genes_dir ~/old_masigpro/MaSigPro_areas_caudal --results results/singleinput_full \
      --out masigpro_vs_edger.csv
"""
import argparse
import csv
import glob
import os
import statistics


def read_list(path, skip_header):
    with open(path, newline="") as fh:
        lines = fh.read().splitlines()
    return [ln.split("\t")[0].strip('"') for ln in lines[1 if skip_header else 0:] if ln.strip()]


def read_dea(path):
    out = {}
    with open(path, newline="") as fh:
        r = csv.DictReader(fh)
        for row in r:
            try:
                out[row["gene"]] = (float(row["logFC"]), float(row["PValue"]), float(row["adj.P.Val"]))
            except (KeyError, ValueError):
                continue
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes_dir", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--areas", default="Dorsal_gm,Medial_gm,Ventral_gm")
    ap.add_argument("--out", default="masigpro_vs_edger.csv")
    a = ap.parse_args()

    rows = []
    for area in a.areas.split(","):
        gfile = os.path.join(a.genes_dir, f"roi_{area}", f"output_sig_pvalues_bPACvsSCI_{area}.txt")
        ufile = os.path.join(a.genes_dir, f"roi_{area}", f"initial_filtered_genes_{area}.txt")
        if not os.path.exists(gfile):
            print(f"[skip] {area}: no {gfile}")
            continue
        genes = set(read_list(gfile, skip_header=True))
        univ = None
        if os.path.exists(ufile):
            univ = set(open(ufile).read().split())
        supported = set()
        print(f"\n== {area}: {len(genes)} maSigPro genes" + (f", universe {len(univ)}" if univ else ""))
        files = sorted(glob.glob(os.path.join(a.results, "contrasts", "*", "DEA_areas_good", area,
                                              f"DEA_{area}_pseudobulk.csv")))
        if not files:
            print("  no DEA files found under", a.results)
        for f in files:
            contrast = f.split(os.sep)[-4]
            dea = read_dea(f)
            g = [x for x in genes if x in dea]
            u = [x for x in (univ if univ else dea) if x in dea]
            if not g or not u:
                continue
            frac = lambda ks: sum(dea[k][1] < 0.05 for k in ks) / len(ks)
            fdr_hits = [k for k in g if dea[k][2] < 0.05]
            supported.update(fdr_hits)
            med = statistics.median(dea[k][0] for k in g)
            same = sum((dea[k][0] > 0) == (med > 0) for k in g) / len(g)
            rows.append(dict(area=area, contrast=contrast, n_list=len(genes), n_list_tested=len(g),
                             n_universe=len(u), p05_list=round(frac(g), 3), p05_universe=round(frac(u), 3),
                             list_fdr05=len(fdr_hits), edger_fdr05_universe=sum(dea[k][2] < 0.05 for k in u),
                             frac_same_sign_as_median=round(same, 3)))
            r = rows[-1]
            print(f"  {contrast:28s} raw p<0.05: list {r['p05_list']:.3f} vs universe {r['p05_universe']:.3f} | "
                  f"list FDR<0.05: {r['list_fdr05']:3d} (universe {r['edger_fdr05_universe']}) | same sign {r['frac_same_sign_as_median']:.2f}")
        print(f"  maSigPro genes supported by >=1 contrast at FDR<0.05: {len(supported)} / {len(genes)}")

    if rows:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print("\nwritten", a.out)


if __name__ == "__main__":
    main()
