#!/usr/bin/env python3
"""Random-subset control for the maSigPro expression sensitivity analysis.

By default the random draws only drop NON-flagged samples, so they isolate the
effect of sample size from the effect of removing the flagged sections.

Question: when the three flagged sections are dropped (15 -> 12 samples), the
maSigPro expression gene lists overlap only partly with the full run. Is that
because of *which* samples were dropped (the flagged ones), or simply because
there are fewer samples? This control drops the same NUMBER of samples at random
(at most one per condition, so every condition keeps >= 2 samples, like the real
drop) and measures the same overlap with the full run.

Only the maSigPro expression step is re-run. It uses the counts and delineation
files already extracted by the full run, so no cell2location / CSIDE is needed.

Step 1 (any machine, reads two CSVs, writes small files):
  python3 scripts/sensitivity_random_subsets.py make \
      --sheet assets/configs/samplesheet_l3_full.csv \
      --flagged_sheet assets/configs/samplesheet_l3_full_no_flagged.csv \
      --full ../cells2spine-nf/results/full_main \
      --image <path to ghcr.io-quiquevb23-cells2spine-r-enrichment-latest.img> \
      --out results/sensitivity_random --n 5 --seed 1

  then submit:  sbatch results/sensitivity_random/run_draws.sbatch

Step 2 (after the array job finished; reads result files only):
  python3 scripts/sensitivity_random_subsets.py compare \
      --full ../cells2spine-nf/results/full_main \
      --sens results/sensitivity_no_flagged \
      --out  results/sensitivity_random

Requires pandas for `compare` only.
"""
import argparse
import csv
import itertools
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BASELINE = "healthy"
GROUP_ORDER = "SCI,bPAC"
OPTS = "--degree 2 --Q 0.05 --alfa 0.05 --rsq 0.4 --k 9"


def read_sheet(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def make(args):
    rows = read_sheet(args.sheet)
    flagged_rows = {r["sample"] for r in read_sheet(args.flagged_sheet)}
    all_samples = [r["sample"] for r in rows]
    flagged = sorted(set(all_samples) - flagged_rows)
    n_drop = len(flagged)
    by_cond = {}
    for r in rows:
        by_cond.setdefault(r["condition"], []).append(r["sample"])
    conds = sorted(by_cond)
    if n_drop == 0 or n_drop > len(conds):
        sys.exit(f"cannot drop {n_drop} samples with one per condition ({len(conds)} conditions)")
    for c, ss in by_cond.items():
        if len(ss) < 3:
            sys.exit(f"condition {c} has only {len(ss)} samples; need >= 3 so 2 remain after a drop")

    # all draws: choose n_drop distinct conditions, one sample from each
    draws = []
    for cs in itertools.combinations(conds, n_drop):
        for pick in itertools.product(*[by_cond[c] for c in cs]):
            if set(pick) == set(flagged):
                continue
            if not args.include_flagged and set(pick) & set(flagged):
                continue  # pure sample-size control: never drop a flagged sample
            draws.append(sorted(pick))
    rng = random.Random(args.seed)
    rng.shuffle(draws)
    draws = draws[: args.n]

    os.makedirs(args.out, exist_ok=True)
    fields = ["sample", "condition", "time", "group"]
    for i, dropped in enumerate(draws, 1):
        d = os.path.join(args.out, f"draw_{i:02d}")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "sample_metadata.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(fields)
            for r in rows:
                if r["sample"] not in dropped:
                    w.writerow([r[k] for k in fields])
        with open(os.path.join(d, "dropped.txt"), "w") as fh:
            fh.write("\n".join(dropped) + "\n")

    out = os.path.abspath(args.out)
    full = os.path.abspath(args.full)
    image = os.path.abspath(args.image)
    n = len(draws)
    sbatch = f"""#!/bin/bash
#SBATCH --job-name=c2s-randsub
#SBATCH --account=gge
#SBATCH --qos=long
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=1-{n}
#SBATCH --output={out}/slurm_%A_%a.log

module load singularity
D={out}/draw_$(printf "%02d" $SLURM_ARRAY_TASK_ID)
mkdir -p $D/masigpro_expression
echo "draw $SLURM_ARRAY_TASK_ID drops: $(tr '\\n' ' ' < $D/dropped.txt)"
singularity exec --bind /storage {image} \\
  Rscript /usr/local/bin/masigpro_expression.R \\
    --counts_dir {full}/extracted/counts \\
    --delineation_dir {full}/extracted/delineation \\
    --sample_metadata $D/sample_metadata.csv \\
    --baseline_group "{BASELINE}" --group_order "{GROUP_ORDER}" \\
    --areas {args.areas} --gene_list NO_FILE \\
    {OPTS} \\
    --outdir $D/masigpro_expression
"""
    path = os.path.join(args.out, "run_draws.sbatch")
    with open(path, "w", newline="\n") as fh:
        fh.write(sbatch)
    print(f"flagged set (reference drop): {flagged}")
    print(f"{len(draws)} random draws written under {args.out}:")
    for i, dropped in enumerate(draws, 1):
        print(f"  draw_{i:02d}: drops {', '.join(dropped)}")
    print(f"submit with: sbatch {path}")


def compare(args):
    import glob

    import pandas as pd

    from sensitivity_compare import sig_gene_sets

    def overlap(full_dir, other_dir, areas):
        res = {}
        for area in areas:
            sf = sig_gene_sets(os.path.join(full_dir, area))
            so = sig_gene_sets(os.path.join(other_dir, area))
            uf = set().union(*sf.values()) if sf else set()
            uo = set().union(*so.values()) if so else set()
            res[area] = (len(uf), len(uo), len(uf & uo),
                         len(uf & uo) / len(uf) if uf else float("nan"),
                         len(uf & uo) / len(uo) if uo else float("nan"))
        return res

    full_dir = os.path.join(args.full, "timecourse", "masigpro_expression")
    areas = sorted(os.path.basename(p) for p in glob.glob(os.path.join(full_dir, "*"))
                   if os.path.isdir(p))
    rows = []
    sens_dir = os.path.join(args.sens, "timecourse", "masigpro_expression")
    for label, d in [("flagged_dropped", sens_dir)] + [
            (os.path.basename(p), os.path.join(p, "masigpro_expression"))
            for p in sorted(glob.glob(os.path.join(args.out, "draw_*")))]:
        if not os.path.isdir(d):
            print(f"[skip] {label}: no masigpro_expression output yet", file=sys.stderr)
            continue
        dropped = ""
        dp = os.path.join(os.path.dirname(d), "dropped.txt")
        if os.path.isfile(dp):
            dropped = ";".join(open(dp).read().split())
        npv = {}
        sp = os.path.join(d, "summary.tsv")
        if os.path.isfile(sp):
            st = pd.read_csv(sp, sep="\t")
            npv = dict(zip(st["area"], st["n_pvector"]))
        for area, (nf, no, sh, ff, fo) in overlap(full_dir, d, areas).items():
            rows.append({"run": label, "dropped": dropped, "area": area,
                         "n_pvector_run": npv.get(area, float("nan")),
                         "sig_full": nf, "sig_run": no, "shared": sh,
                         "frac_full_found": round(ff, 3), "frac_run_in_full": round(fo, 3)})
    df = pd.DataFrame(rows)
    if df.empty:
        sys.exit("nothing to compare")
    os.makedirs(args.out, exist_ok=True)
    df.to_csv(os.path.join(args.out, "masigpro_random_subsets.csv"), index=False)
    print(df.to_string(index=False))
    rnd = df[df["run"].str.startswith("draw_")]
    if len(rnd):
        print("\nRandom draws, mean [min-max] of frac_full_found per area "
              "(compare with the flagged_dropped rows above):")
        for area, g in rnd.groupby("area"):
            print(f"  {area}: {g.frac_full_found.mean():.3f} "
                  f"[{g.frac_full_found.min():.3f}-{g.frac_full_found.max():.3f}]  "
                  f"frac_run_in_full {g.frac_run_in_full.mean():.3f}  "
                  f"sig_run mean {g.sig_run.mean():.0f} "
                  f"[{g.sig_run.min()}-{g.sig_run.max()}]  "
                  f"n_pvector mean {g.n_pvector_run.mean():.0f}")


def recurrence(args):
    """How often is each gene significant across the random draws?

    Genes that are significant in most draws but NOT in the full run point to real signal
    that the 15-sample run misses; genes seen in only one or two draws look like noise.
    Reads result files only.
    """
    import glob
    from collections import Counter

    from sensitivity_compare import sig_gene_sets

    full_dir = os.path.join(args.full, "timecourse", "masigpro_expression")
    areas = sorted(os.path.basename(p) for p in glob.glob(os.path.join(full_dir, "*"))
                   if os.path.isdir(p))
    draws = [os.path.join(p, "masigpro_expression")
             for p in sorted(glob.glob(os.path.join(args.out, "draw_*")))]
    draws = [d for d in draws if os.path.isdir(d)]
    if not draws:
        sys.exit("no draw_*/masigpro_expression folders found")
    n = len(draws)
    print(f"{n} random draws")
    for area in areas:
        sf = sig_gene_sets(os.path.join(full_dir, area))
        full = set().union(*sf.values()) if sf else set()
        cnt = Counter()
        for d in draws:
            so = sig_gene_sets(os.path.join(d, area))
            for g in (set().union(*so.values()) if so else set()):
                cnt[g] += 1
        print(f"\n{area}: full run {len(full)} genes; {len(cnt)} genes significant in >=1 draw")
        print("  k_draws  genes  of_which_in_full  frac_in_full")
        for k in range(n, 0, -1):
            gk = [g for g, c in cnt.items() if c == k]
            inf = sum(1 for g in gk if g in full)
            print(f"  {k:7d}  {len(gk):5d}  {inf:16d}  {inf / len(gk) if gk else float('nan'):12.3f}")
        hit = Counter(cnt.get(g, 0) for g in full)
        print("  full-run genes by number of draws that recover them: " +
              ", ".join(f"{k}:{hit[k]}" for k in range(0, n + 1)))
        core = [g for g, c in cnt.items() if c >= max(2, int(0.8 * n)) and g not in full]
        print(f"  genes in >={max(2, int(0.8 * n))} draws but NOT in the full run: {len(core)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("make")
    m.add_argument("--sheet", required=True, help="samplesheet of the full run")
    m.add_argument("--flagged_sheet", required=True, help="samplesheet without the flagged samples")
    m.add_argument("--full", required=True, help="results folder of the full run (needs extracted/)")
    m.add_argument("--image", required=True, help="r-enrichment .img (contains masigpro_expression.R)")
    m.add_argument("--out", required=True)
    m.add_argument("--n", type=int, default=5)
    m.add_argument("--seed", type=int, default=1)
    m.add_argument("--areas", default="Dorsal_gm,Medial_gm,Ventral_gm")
    m.add_argument("--include_flagged", action="store_true",
                   help="allow draws that also drop flagged samples (default: only non-flagged are dropped)")
    c = sub.add_parser("compare")
    c.add_argument("--full", required=True)
    c.add_argument("--sens", required=True, help="results folder of the flagged-dropped run")
    c.add_argument("--out", required=True, help="folder with the draw_* directories")
    r = sub.add_parser("recurrence", help="how often each gene is significant across the draws")
    r.add_argument("--full", required=True)
    r.add_argument("--out", required=True, help="folder with the draw_* directories")
    args = ap.parse_args()
    {"make": make, "compare": compare, "recurrence": recurrence}[args.cmd](args)


if __name__ == "__main__":
    main()
