#!/usr/bin/env python3
"""
Build the single-nucleus reference h5ad for the R6/2 HD dataset (Burns et al., Neuron 2025) from
GEO GSE284468 (10x FLEX, 3 NT + 3 R6/2 male mice at P0, 4wk and 12wk; 18 count tables) and the
authors' per-nucleus annotation tables (sent by M. Burns, one CSV per timepoint: p0_meta.csv,
4wk_meta.csv, 12wk_meta.csv; columns orig.ident, Genotype, cell_type, seurat_clusters, ...).

Matching:
  * GEO file name  GSM<id>_<mouse>[_<timepoint>]_<NT|R62>_counts.csv.gz  gives the mouse id
    (e.g. 1-6, 1b-5, 1-p0-1), the timepoint (p0 in the id, or 4wk / 12wk) and the genotype.
  * Count-table columns are R-mangled barcodes (AAAC...TTAGG.1_6); the annotation row names are the
    Seurat names (AAAC...TTAGG-1_6). The first '.' before '<n>_<n>' is turned back into '-'.
  * Every matched nucleus must carry the same mouse id in orig.ident as its file (1-P0_1 == 1-p0-1
    after lower-casing and '_' -> '-'); the script stops if not.
  * Only annotated nuclei are kept (the authors' QC); unmatched barcodes are counted and reported.

Output obs columns (what cells2spine-nf needs: ref_label column, 'sample', 'condition'):
  sample      mouse id (as in the file name)
  timepoint   P0 | 4wk | 12wk ;  time  0 | 4 | 12 (weeks)
  genotype    NT | R62
  condition   <genotype>_<timepoint>  (same labels as the spatial samplesheet, e.g. R62_4wk)
  cell_type_original   the authors' label
  cell_type   harmonised label across timepoints (from --label_map; review that file)
  plus seurat_clusters, nCount_RNA, nFeature_RNA, percent.mt from the annotation tables.
X = layers['counts'] = raw integer counts (sparse, nuclei x genes).

Run inside the cell2loc image (pandas, scipy, anndata), as a batch job (18 dense CSVs, ~9,000 nuclei each):
  singularity exec <cells2spine-cell2loc img> python3 prepare_r62_hd_reference.py \
      --snrna_dir /storage/gge/Quique/Cells2SpineData/r62_hd/snrna \
      --annot_dir /storage/gge/Quique/Cells2SpineData/r62_hd/annotations \
      --label_map celltype_map_r62_hd.csv \
      --out /storage/gge/Quique/Cells2SpineData/r62_hd/prepared/reference/r62_hd_snrna_ref.h5ad
  (add --check to only parse the file names and annotation tables and print the matching plan)
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

FNAME = re.compile(r"^(GSM\d+)_(?P<mouse>.+?)(?:_(?P<tp>4wk|12wk))?_(?P<geno>NT|R62)_counts\.csv\.gz$")
TP_WEEKS = {"P0": 0, "4wk": 4, "12wk": 12}
META_FILE = {"P0": "p0_meta.csv", "4wk": "4wk_meta.csv", "12wk": "12wk_meta.csv"}


def norm_id(x):
    return str(x).lower().replace("_", "-")


def parse_files(snrna_dir):
    rows = []
    for path in sorted(glob.glob(os.path.join(snrna_dir, "*_counts.csv.gz"))):
        m = FNAME.match(os.path.basename(path))
        if not m:
            raise SystemExit(f"unexpected file name: {os.path.basename(path)}")
        mouse = m.group("mouse")
        tp = m.group("tp") or ("P0" if "p0" in mouse.lower() else None)
        if tp is None:
            raise SystemExit(f"cannot tell the timepoint of {os.path.basename(path)}")
        rows.append({"path": path, "mouse": mouse, "timepoint": tp, "genotype": m.group("geno")})
    if not rows:
        raise SystemExit(f"no *_counts.csv.gz files in {snrna_dir}")
    return pd.DataFrame(rows)


def fix_barcode(b):
    return re.sub(r"\.(\d+_\d+)$", r"-\1", b)


def read_counts(path, chunksize=2000):
    """Dense gene x cell CSV -> (cells x genes CSR int32, barcodes, genes)."""
    blocks, genes = [], []
    cells = None
    for chunk in pd.read_csv(path, index_col=0, chunksize=chunksize):
        if cells is None:
            cells = [fix_barcode(c) for c in chunk.columns]
        genes.extend(chunk.index.astype(str))
        blocks.append(sp.csr_matrix(chunk.to_numpy(dtype=np.int32)))
    X = sp.vstack(blocks).T.tocsr()
    return X, np.array(cells), np.array(genes)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snrna_dir", required=True)
    ap.add_argument("--annot_dir", required=True)
    ap.add_argument("--label_map", required=True, help="CSV: timepoint, cell_type_original, cell_type")
    ap.add_argument("--out", required=True)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()

    files = parse_files(a.snrna_dir)
    lmap = pd.read_csv(a.label_map)
    need = {"timepoint", "cell_type_original", "cell_type"}
    if not need.issubset(lmap.columns):
        raise SystemExit(f"--label_map needs columns {sorted(need)}")
    lmap = {(r.timepoint, r.cell_type_original): r.cell_type for r in lmap.itertuples()}

    metas = {}
    for tp, fn in META_FILE.items():
        m = pd.read_csv(os.path.join(a.annot_dir, fn), index_col=0)
        m["mouse_norm"] = m["orig.ident"].map(norm_id)
        missing = sorted({ct for ct in m["cell_type"].unique() if (tp, ct) not in lmap})
        if missing:
            raise SystemExit(f"{tp}: cell types not in --label_map: {missing}")
        metas[tp] = m

    print(f"{len(files)} count tables")
    for r in files.itertuples():
        m = metas[r.timepoint]
        n_ann = int((m["mouse_norm"] == norm_id(r.mouse)).sum())
        print(f"  {r.timepoint:5s} {r.genotype:4s} {r.mouse:8s} annotated nuclei in table: {n_ann}")
        if n_ann == 0:
            raise SystemExit(f"{r.mouse}: no nucleus with this orig.ident in {META_FILE[r.timepoint]}")
    if a.check:
        return 0

    import anndata as ad
    parts, genes0 = [], None
    for r in files.itertuples():
        X, cells, genes = read_counts(r.path)
        if genes0 is None:
            genes0 = genes
        elif not np.array_equal(genes, genes0):
            raise SystemExit(f"{r.mouse}: gene list differs from the first table")
        m = metas[r.timepoint]
        hit = pd.Index(cells).isin(m.index)
        X, cells = X[hit], cells[hit]
        ann = m.loc[cells]
        bad = ann["mouse_norm"] != norm_id(r.mouse)
        if bad.any():
            raise SystemExit(f"{r.mouse}: {int(bad.sum())} barcodes are annotated to another mouse "
                             f"({sorted(ann.loc[bad, 'orig.ident'].unique())})")
        obs = pd.DataFrame({
            "sample": r.mouse, "timepoint": r.timepoint, "time": TP_WEEKS[r.timepoint],
            "genotype": r.genotype, "condition": f"{r.genotype}_{r.timepoint}",
            "cell_type_original": ann["cell_type"].values,
            "cell_type": [lmap[(r.timepoint, c)] for c in ann["cell_type"]],
            "seurat_clusters": ann["seurat_clusters"].astype(str).values,
            "nCount_RNA": ann["nCount_RNA"].values, "nFeature_RNA": ann["nFeature_RNA"].values,
            "percent_mt": ann["percent.mt"].values}, index=pd.Index(cells))
        n_ann = int((m["mouse_norm"] == norm_id(r.mouse)).sum())
        print(f"{r.mouse} ({r.genotype}_{r.timepoint}): "
              f"{len(hit)} barcodes in table, {int(hit.sum())} annotated kept, "
              f"{n_ann - int(hit.sum())} annotated not found", flush=True)
        A = ad.AnnData(X=X, obs=obs)
        A.var_names = pd.Index(genes0)
        parts.append(A)

    A = ad.concat(parts, join="outer", merge="same")
    A.obs_names_make_unique()
    A.var_names_make_unique()
    A.layers["counts"] = A.X.copy()
    for c in ["sample", "timepoint", "genotype", "condition", "cell_type_original", "cell_type", "seurat_clusters"]:
        A.obs[c] = A.obs[c].astype("category")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    A.write_h5ad(a.out)
    print(f"\n{A.n_obs} nuclei x {A.n_vars} genes -> {a.out}")
    print(pd.crosstab(A.obs["cell_type"], A.obs["condition"]).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
