#!/usr/bin/env python3
"""Convert an old-style config (sample_metadata + spatial_input) to a samplesheet + a new config.

The old input listed the samples inside the JSON config and found each sample's h5ad as
<spatial_input>/<sample>/outs/matrices/<spatial_h5ad_glob>. The pipeline now has a single input,
a samplesheet CSV (--input), one row per sample. This script writes that CSV and a copy of the
config without the old keys (sample_metadata, spatial_input, spatial_h5ad_glob, conditions),
with "input" pointing at the CSV. delineation_obs_key and all other keys are kept: the h5ad
files keep their areas in that obs column.

Run it where the data are (the HPC), so each h5ad path is checked:

    python3 scripts/legacy_to_samplesheet.py assets/configs/config_l3_full.json \\
        --out_config assets/configs/config_l3_full.json \\
        --out_sheet  assets/configs/samplesheet_l3_full.csv

Only the Python standard library is used.
"""
import argparse
import csv
import glob
import json
import os
import posixpath
import sys

OLD_KEYS = ("sample_metadata", "spatial_input", "spatial_h5ad_glob", "conditions")
COLUMNS = ["sample", "condition", "time", "group", "spaceranger", "h5ad", "delineation"]


def find_h5ad(spatial_input, sample, pattern, check):
    # posix paths: the data live on a Linux machine, even if this runs elsewhere
    folder = posixpath.join(spatial_input, sample, "outs", "matrices")
    hits = sorted(glob.glob(posixpath.join(folder, pattern)))
    if len(hits) == 1:
        return hits[0], None
    if len(hits) > 1:
        sys.exit(f"[ERROR] {sample}: {len(hits)} files match {posixpath.join(folder, pattern)}: {hits}")
    if check:
        sys.exit(f"[ERROR] {sample}: no file matches {posixpath.join(folder, pattern)} "
                 f"(run this on the machine that has the data, or use --no_check)")
    guess = posixpath.join(folder, pattern.replace("*", sample))
    return guess, f"{sample}: file not found here, guessed {guess}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("config", help="old-style JSON config (with sample_metadata and spatial_input)")
    p.add_argument("--out_config", help="new config (default: <config stem>_new.json)")
    p.add_argument("--out_sheet", help="samplesheet CSV (default: samplesheet_<config stem>.csv next to the config)")
    p.add_argument("--no_check", action="store_true",
                   help="do not require the h5ad files to exist: a missing file gets a guessed path "
                        "(the '*' of the glob replaced by the sample name) and a warning")
    a = p.parse_args()

    with open(a.config, encoding="utf-8") as fh:
        cfg = json.load(fh)
    missing = [k for k in ("sample_metadata", "spatial_input") if not cfg.get(k)]
    if missing:
        sys.exit(f"[ERROR] {a.config} has no {', '.join(missing)}: nothing to convert "
                 f"(already a samplesheet config?)")
    if cfg.get("input"):
        sys.exit("[ERROR] the config already has 'input'; the old and new inputs cannot be mixed")

    stem = os.path.splitext(os.path.basename(a.config))[0]
    folder = os.path.dirname(a.config) or "."
    out_sheet = a.out_sheet or posixpath.join(folder.replace(os.sep, "/"), f"samplesheet_{stem}.csv")
    out_config = a.out_config or posixpath.join(folder.replace(os.sep, "/"), f"{stem}_new.json")
    pattern = cfg.get("spatial_h5ad_glob", "*.h5ad")

    rows, warnings = [], []
    for m in cfg["sample_metadata"]:
        path, warn = find_h5ad(cfg["spatial_input"], m["sample"], pattern, check=not a.no_check)
        if warn:
            warnings.append(warn)
        rows.append({
            "sample": m["sample"], "condition": m["condition"],
            "time": "" if m.get("time") is None else m["time"],
            "group": m.get("group") or "",
            "spaceranger": "", "h5ad": path, "delineation": "",
        })

    with open(out_sheet, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    # new config: same key order, old keys dropped, "input" right after single_cell_ref
    new_cfg = {}
    for k, v in cfg.items():
        if k in OLD_KEYS:
            continue
        new_cfg[k] = v
        if k == "single_cell_ref":
            new_cfg["input"] = out_sheet.replace(os.sep, "/")
    new_cfg.setdefault("input", out_sheet.replace(os.sep, "/"))
    with open(out_config, "w", encoding="utf-8") as fh:
        json.dump(new_cfg, fh, indent=2)
        fh.write("\n")

    print(f"wrote {out_sheet} ({len(rows)} samples) and {out_config}")
    if cfg.get("areas") and not cfg.get("delineation_obs_key"):
        print("[WARN] the config has 'areas' but no 'delineation_obs_key': the h5ad areas will not be found")
    for w_ in warnings:
        print("[WARN]", w_)
    if warnings:
        print("[WARN] re-run without --no_check on the machine with the data to verify the paths")


if __name__ == "__main__":
    main()
