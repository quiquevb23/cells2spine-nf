#!/usr/bin/env python3
"""
SPATIAL_QC: spot-level QC report and plots for all prepared spatial samples. Report only:
nothing is filtered here (optional filtering happens in prepare_spatial.py).

Input : one or more sample dirs <dir>/<sample>/outs/matrices/<sample>.h5ad (raw counts in
        layers['counts'] or X; coordinates in obsm['spatial']; areas in obs['manual_delineation']
        when present; H&E in uns['spatial'] when present).
Output (--out_dir):
  qc_spots.csv.gz              one row per spot: sample, barcode, area, matter, umi, genes, pct_mt, low_umi
  qc_per_sample_area.csv       per sample x area: spots, median UMI/genes/%mt, n and % spots below --low_umi
  qc_per_sample.csv            per sample + flag (LOW_DEPTH / MANY_LOW_SPOTS)
  qc_thresholds_per_matter.csv MAD-based borderline/low thresholds per area class (gm/wm or all)
  plots/<sample>_qc.png        H&E | UMI | genes | %mito | low-count spots
  plots/grid_{umi,genes,pct_mt,low_umi}.png   all samples on shared colour scales
  plots/summary_per_sample.png, plots/umi_per_area_heatmap.png, plots/umi_by_matter.png (if areas)
"""
import argparse, glob, os, re, sys
import numpy as np, pandas as pd, scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Circle
from matplotlib.colors import LogNorm, Normalize
from scipy.spatial import cKDTree

AREA_KEY = "manual_delineation"


def matter_of(area):
    a = str(area).lower()
    return "gm" if a.endswith("_gm") else "wm" if a.endswith("_wm") else "all"


def spot_metrics(ad):
    """total_counts / n_genes_by_counts / pct_counts_mt from raw counts (cached in obs if present)."""
    if {"total_counts", "n_genes_by_counts", "pct_counts_mt"} <= set(ad.obs.columns):
        return ad.obs["total_counts"].astype(float), ad.obs["n_genes_by_counts"].astype(float), \
               ad.obs["pct_counts_mt"].astype(float)
    X = ad.layers["counts"] if "counts" in ad.layers else ad.X
    umi = np.asarray(X.sum(1)).ravel().astype(float)
    genes = np.asarray((X > 0).sum(1)).ravel().astype(float)
    mt = ad.var_names.str.lower().str.startswith("mt-")
    mtc = np.asarray(X[:, np.where(mt)[0]].sum(1)).ravel() if mt.any() else np.zeros(ad.n_obs)
    return (pd.Series(umi, ad.obs_names), pd.Series(genes, ad.obs_names),
            pd.Series(100 * mtc / np.maximum(umi, 1), ad.obs_names))


def load(path):
    ad = sc.read_h5ad(path)
    sample = os.path.basename(path)[:-5]
    umi, genes, mt = spot_metrics(ad)
    df = pd.DataFrame({"sample": sample, "barcode": ad.obs_names, "umi": umi.values,
                       "genes": genes.values, "pct_mt": mt.values})
    df["area"] = ad.obs[AREA_KEY].astype(str).values if AREA_KEY in ad.obs else "all"
    df["matter"] = df["area"].map(matter_of)
    xy = np.asarray(ad.obsm["spatial"], float)
    img, scale = None, 1.0
    lib = ad.uns.get("spatial", {})
    if sample in lib or len(lib) == 1:
        d = lib[sample] if sample in lib else next(iter(lib.values()))
        if "images" in d and "lowres" in d["images"]:
            img = d["images"]["lowres"]
            scale = d.get("scalefactors", {}).get("tissue_lowres_scalef", 1.0)
    return sample, df, xy * scale, img


def draw(ax, xy, vals, img, norm, cmap="viridis", title=""):
    if img is not None:
        ax.imshow(img)
    r = 0.5 * np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])
    pc = PatchCollection([Circle(p, r) for p in xy], cmap=cmap, norm=norm, linewidths=0)
    pc.set_array(np.asarray(vals)); ax.add_collection(pc)
    # crop to the spots (the H&E can show the whole capture area with several sections)
    m = 6 * r
    ax.set_xlim(xy[:, 0].min() - m, xy[:, 0].max() + m)
    ax.set_ylim(xy[:, 1].max() + m, xy[:, 1].min() - m)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(title, fontsize=8)
    return pc


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--spatial_dirs", nargs="+", required=True, help="sample dirs (<dir>/outs/matrices/*.h5ad)")
    p.add_argument("--out_dir", default="spatial_qc")
    p.add_argument("--low_umi", type=float, default=1000, help="spots below this UMI count are 'low' (default 1000)")
    p.add_argument("--flag_depth_fraction", type=float, default=0.5,
                   help="flag a sample whose median UMI is below this fraction of the median across samples")
    p.add_argument("--flag_low_fraction", type=float, default=0.2,
                   help="flag a sample with more than this fraction of low spots")
    p.add_argument("--mad", type=float, default=3.0, help="MAD multiplier for the threshold table")
    a = p.parse_args()
    plots = os.path.join(a.out_dir, "plots"); os.makedirs(plots, exist_ok=True)

    paths = sorted(f for d in a.spatial_dirs for f in glob.glob(os.path.join(d, "outs", "matrices", "*.h5ad")))
    if not paths:
        raise SystemExit(f"no h5ad found under {a.spatial_dirs}")
    items = [load(f) for f in paths]
    spots = pd.concat([d for _, d, _, _ in items], ignore_index=True)
    spots["low_umi"] = spots["umi"] < a.low_umi
    spots.to_csv(os.path.join(a.out_dir, "qc_spots.csv.gz"), index=False)

    # ---- tables
    def agg(g):
        return pd.Series({"n_spots": len(g), "median_umi": g.umi.median(), "median_genes": g.genes.median(),
                          "median_pct_mt": g.pct_mt.median(), "n_low_umi": int(g.low_umi.sum()),
                          "pct_low_umi": 100 * g.low_umi.mean()})
    per_area = spots.groupby(["sample", "area"]).apply(agg, include_groups=False).reset_index()
    per_area.to_csv(os.path.join(a.out_dir, "qc_per_sample_area.csv"), index=False)
    ps = spots.groupby("sample").apply(agg, include_groups=False).reset_index()
    ref = ps["median_umi"].median()
    ps["flag"] = ""
    ps.loc[ps.median_umi < a.flag_depth_fraction * ref, "flag"] += "LOW_DEPTH;"
    ps.loc[ps.pct_low_umi > 100 * a.flag_low_fraction, "flag"] += "MANY_LOW_SPOTS;"
    ps.to_csv(os.path.join(a.out_dir, "qc_per_sample.csv"), index=False)
    rows = []
    for m, g in spots.groupby("matter"):
        r = {"matter": m, "n_spots": len(g)}
        for k, col in (("umi", "umi"), ("genes", "genes")):
            lv = np.log10(g[col].clip(lower=1)); med = lv.median(); mad = 1.4826 * (lv - med).abs().median()
            r[f"{k}_border"] = 10 ** (med - a.mad * mad * 0.67); r[f"{k}_low"] = 10 ** (med - a.mad * mad)
        r["median_umi"] = g.umi.median(); r["median_genes"] = g.genes.median()
        rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, "qc_thresholds_per_matter.csv"), index=False)
    print(ps.to_string(index=False))
    flagged = ps[ps.flag != ""]
    print(f"\n[QC] {len(ps)} samples, {len(spots)} spots; flagged samples: "
          f"{', '.join(flagged['sample'] + ' (' + flagged['flag'] + ')') if len(flagged) else 'none'}")

    # ---- per-sample figures
    nu = LogNorm(max(spots.umi.min(), 1), spots.umi.max())
    ng = LogNorm(max(spots.genes.min(), 1), spots.genes.max())
    nm = Normalize(0, max(spots.pct_mt.quantile(0.99), 1))
    for sample, d, xy, img in items:
        d = d.assign(low=d.umi < a.low_umi)
        fig, axs = plt.subplots(1, 5, figsize=(20, 4))
        if img is not None:
            axs[0].imshow(img); axs[0].axis("off"); axs[0].set_title(f"{sample} H&E", fontsize=8)
            r0 = 0.5 * np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])
            axs[0].set_xlim(xy[:, 0].min() - 6 * r0, xy[:, 0].max() + 6 * r0)
            axs[0].set_ylim(xy[:, 1].max() + 6 * r0, xy[:, 1].min() - 6 * r0)
        else:
            axs[0].axis("off"); axs[0].set_title("no image", fontsize=8)
        for ax, v, n, t in ((axs[1], d.umi, nu, "UMI"), (axs[2], d.genes, ng, "genes"),
                            (axs[3], d.pct_mt, nm, "% mito")):
            fig.colorbar(draw(ax, xy, v, img, n, title=t), ax=ax, fraction=0.04)
        draw(axs[4], xy, d.low.astype(int), img, Normalize(0, 1), "Reds",
             f"UMI < {a.low_umi:g}: {int(d.low.sum())} ({100 * d.low.mean():.1f}%)")
        fig.tight_layout(); fig.savefig(os.path.join(plots, f"{sample}_qc.png"), dpi=110); plt.close(fig)

    # ---- grids over all samples
    n = len(items); nc = min(6, n); nr = int(np.ceil(n / nc))
    for name, col, norm, cmap in (("umi", "umi", nu, "viridis"), ("genes", "genes", ng, "viridis"),
                                  ("pct_mt", "pct_mt", nm, "viridis"), ("low_umi", "low", Normalize(0, 1), "Reds")):
        fig, axs = plt.subplots(nr, nc, figsize=(3.2 * nc, 3 * nr), squeeze=False)
        for ax in axs.ravel(): ax.axis("off")
        for ax, (sample, d, xy, img) in zip(axs.ravel(), items):
            v = (d.umi < a.low_umi).astype(int) if col == "low" else d[col]
            draw(ax, xy, v, img, norm, cmap, sample)
        fig.tight_layout(); fig.savefig(os.path.join(plots, f"grid_{name}.png"), dpi=100); plt.close(fig)

    # ---- summaries
    fig, axs = plt.subplots(1, 4, figsize=(18, 4)); order = list(ps["sample"])
    for ax, col, t in ((axs[0], "umi", "UMI per spot"), (axs[1], "genes", "genes per spot"),
                       (axs[2], "pct_mt", "% mito")):
        ax.boxplot([spots.loc[spots["sample"] == s, col] for s in order], showfliers=False)
        ax.set_xticks(range(1, n + 1)); ax.set_xticklabels(order, rotation=90, fontsize=6); ax.set_title(t)
    axs[3].bar(range(n), ps.pct_low_umi); axs[3].set_xticks(range(n)); axs[3].set_xticklabels(order, rotation=90, fontsize=6)
    axs[3].set_title(f"% spots UMI < {a.low_umi:g}")
    fig.tight_layout(); fig.savefig(os.path.join(plots, "summary_per_sample.png"), dpi=110); plt.close(fig)

    if spots["area"].nunique() > 1:
        piv = per_area.pivot(index="sample", columns="area", values="median_umi")
        fig, ax = plt.subplots(figsize=(1.0 * piv.shape[1] + 3, 0.3 * piv.shape[0] + 2))
        im = ax.imshow(piv.values, aspect="auto", cmap="viridis")
        ax.set_xticks(range(piv.shape[1])); ax.set_xticklabels(piv.columns, rotation=45, ha="right")
        ax.set_yticks(range(piv.shape[0])); ax.set_yticklabels(piv.index, fontsize=6)
        fig.colorbar(im, label="median UMI"); fig.tight_layout()
        fig.savefig(os.path.join(plots, "umi_per_area_heatmap.png"), dpi=110); plt.close(fig)
    if {"gm", "wm"} <= set(spots["matter"]):
        fig, ax = plt.subplots(figsize=(max(8, n * 0.4), 4))
        for k, (m, c) in enumerate((("gm", "tab:blue"), ("wm", "tab:orange"))):
            ax.boxplot([spots.loc[(spots["sample"] == s) & (spots.matter == m), "umi"] for s in order],
                       positions=np.arange(n) * 3 + k, widths=0.8, showfliers=False,
                       boxprops=dict(color=c), medianprops=dict(color=c))
        ax.set_xticks(np.arange(n) * 3 + 0.5); ax.set_xticklabels(order, rotation=90, fontsize=6)
        ax.set_title("UMI per spot: grey matter (blue) vs white matter (orange)"); fig.tight_layout()
        fig.savefig(os.path.join(plots, "umi_by_matter.png"), dpi=110); plt.close(fig)
    print(f"[OK] report in {a.out_dir}")


if __name__ == "__main__":
    sys.exit(main())
