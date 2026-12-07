#!/usr/bin/env python3
"""TP regional validation, step 1 (Python): label spots by distance to the lesion centre and
build pseudobulk counts per (sample, region). Step 2 (02_edger_regions.R) runs edgeR.

Standalone analysis, not part of the pipeline. Run it through sbatch / an interactive
session, not on the login node.

Usage:
  python 01_bin_and_pseudobulk.py PREPARED_SPATIAL_DIR OUT_DIR
  PREPARED_SPATIAL_DIR = /storage/gge/Quique/TabulaeParalytica/prepared/spatial
"""
import glob, os, sys
import numpy as np, pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d

PX_PER_UM = 1.72
LABELS = ["lesion", "d250", "d500", "gt1000"]
LESION_GENES = ["Col1a1", "Col6a3", "Pf4"]
SMOOTH_UM = 150          # gaussian sigma of the profile along the long axis
BIN_UM = 50              # profile resolution

prep, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
fs = sorted(glob.glob(os.path.join(prep, "*", "outs", "matrices", "*.h5ad")))
assert fs, "no h5ads found"

rows, pb, lab_all = [], [], []
fig, axes = plt.subplots(3, 3, figsize=(15, 9)); axes = axes.ravel()
for i, f in enumerate(fs):
    a = sc.read_h5ad(f)
    s = a.obs["sample"].iloc[0]; cond = a.obs["condition"].iloc[0]
    X = a.layers["counts"]
    xy = np.asarray(a.obsm["spatial"], float)
    # long axis = the one with the larger extent
    ax = int(np.ptp(xy[:, 1]) > np.ptp(xy[:, 0]))
    pos = (xy[:, ax] - xy[:, ax].min()) / PX_PER_UM          # um along long axis
    # lesion score: mean z-scored log-CPM of the lesion genes
    tot = np.asarray(X.sum(1)).ravel()
    sc_ = []
    for g in LESION_GENES:
        v = np.asarray(X[:, a.var_names.get_loc(g)].todense() if hasattr(X, "todense")
                       else X[:, a.var_names.get_loc(g)]).ravel()
        v = np.log1p(v / tot * 1e4); sc_.append((v - v.mean()) / (v.std() + 1e-9))
    score = np.mean(sc_, 0)
    nb = int(np.ceil(pos.max() / BIN_UM)) + 1
    idx = (pos / BIN_UM).astype(int)
    prof = np.bincount(idx, score, nb) / np.maximum(np.bincount(idx, minlength=nb), 1)
    prof = gaussian_filter1d(prof, SMOOTH_UM / BIN_UM)
    if cond == "uninjured":                    # no lesion: use section midpoint
        centre = pos.max() / 2
    else:
        centre = (np.argmax(prof) + 0.5) * BIN_UM
    dist = np.abs(pos - centre)
    # Skinnider bands: lesion <=250 um | 250-500 | 500-1000 | >1000 (rostral+caudal pooled)
    lab = np.where(dist <= 250, "lesion", np.where(dist <= 500, "d250",
          np.where(dist <= 1000, "d500", "gt1000")))
    obs = pd.DataFrame({"sample": s, "condition": cond, "barcode": a.obs_names,
                        "pos_um": pos, "dist_um": dist, "region": lab,
                        "lesion_score": score})
    lab_all.append(obs)
    print(s, cond, f"centre={centre:.0f} um of {pos.max():.0f}", pd.Series(lab).value_counts().to_dict())
    # pseudobulk per region
    for r in LABELS:
        m = lab == r
        if m.sum() == 0: continue
        pb.append(pd.Series(np.asarray(X[m].sum(0)).ravel(), index=a.var_names,
                            name=f"{s}|{r}"))
        rows.append({"col": f"{s}|{r}", "sample": s, "condition": cond, "region": r,
                     "n_spots": int(m.sum())})
    axes[i].plot(np.arange(nb) * BIN_UM, prof); axes[i].axvline(centre, color="r")
    axes[i].set_title(f"{s} ({cond})"); axes[i].set_xlabel("um along long axis")
plt.tight_layout(); plt.savefig(os.path.join(out, "lesion_profiles.png"), dpi=120)

pd.concat(lab_all).to_csv(os.path.join(out, "spot_regions.csv"), index=False)
pd.DataFrame(rows).to_csv(os.path.join(out, "pseudobulk_meta.csv"), index=False)
pd.concat(pb, axis=1).to_csv(os.path.join(out, "pseudobulk_counts.csv"))
print("wrote", out)
