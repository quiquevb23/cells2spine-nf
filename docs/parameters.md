# Parameter reference: what a config contains

A run is configured with a JSON file passed with `-params-file` (one dash, a Nextflow option).
Any parameter can also be given on the command line with two dashes, and the command line wins:

```bash
nextflow run main.nf -profile slurm \
  -params-file assets/configs/config_l3_full.json \
  --outdir results/my_run
```

Parameters are checked against `nextflow_schema.json` before anything runs: wrong types,
missing required parameters, unknown values (for example `organism`) and missing paths stop the
run with a message. `nextflow run main.nf --help` lists them. The defaults are in `main.nf`
(top of the file) and `nextflow.config`.

Working examples: `assets/configs/config_l3_full.json` + `samplesheet_l3_full.csv` (15 samples, h5ad input),
`config_l3_test_samplesheet.json` + `samplesheet_l3_test.csv` (2 samples, Space Ranger input),
`config_tp_2d.json` (public mouse data). One config per tissue segment: never mix segments.

## 1. Required

| Parameter | Meaning |
|---|---|
| `single_cell_ref` | Path to the single-cell / single-nucleus reference `.h5ad`. It needs a cell-type column (`ref_label`), a `sample` column, and an `obs['condition']` column whose labels match the conditions used by `reference_by` / `reference_conditions`. |
| `ref_label` | Name of the `obs` column with the cell-type labels. |
| `organism` | `rat`, `mouse` or `human`. Selects the gene annotation for enrichment (OrgDb, KEGG, Reactome). |
| `input` | The samplesheet CSV (section 2). |

## 2. Samples: the samplesheet (`input`)

There is one way to give the samples: a samplesheet CSV with one row per spatial sample
(checked against `assets/schema_input.json`). Each row says where that sample's data are, as a
Space Ranger folder **or** as an h5ad, so the same config structure works whatever form your data
are in, and a single run can mix both.

| Column | Required | Meaning |
|---|---|---|
| `sample` | yes | Unique name; letters, digits, `_ . -` only. |
| `condition` | yes | Experimental condition (same character rule), e.g. `healthy`, `SCI_10d`. |
| `time` | for time course | Number, e.g. days after injury; 0 for the baseline. |
| `group` | for time course and `reference_by = group` | The time series the sample belongs to, e.g. `healthy`, `SCI`, `bPAC`. Set for all samples or none. |
| `spaceranger` | one of these two | Space Ranger `outs/` folder. |
| `h5ad` | one of these two | AnnData with raw counts and spot coordinates. |
| `delineation` | optional | CSV `barcode, area`: crops to the listed spots and gives each spot its area. Set for all samples or none. |

**Where the areas come from** (skip all of this for whole-tissue data):
- a `delineation` CSV per sample (works for both Space Ranger and h5ad rows), or
- for h5ad rows only: the areas are already in an `obs` column, named by `delineation_obs_key` in the config.

Example, Space Ranger input with delineation CSVs (`assets/configs/samplesheet_l3_test.csv`):

```
sample,condition,time,group,spaceranger,delineation
sp16,healthy,0,healthy,/path/sp16/outs,/path/delineations/sp16_manual_delineation.csv
sp19,SCI_10d,10,SCI,/path/sp19/outs,/path/delineations/sp19_manual_delineation.csv
```

Example, h5ad input with the areas in `obs` (`assets/configs/samplesheet_l3_full.csv`, together with
`"delineation_obs_key": "manual_delineation"` in the config):

```
sample,condition,time,group,spaceranger,h5ad,delineation
sp16,healthy,0,healthy,,/path/indiv_samples/sp16/outs/matrices/sp16_manual_delineation.h5ad,
```

Every sample goes through `PREPARE_SPATIAL`, which is also where the optional spot QC filters
(section 7) are applied.

### Converting an old config

Older configs listed the samples inside the JSON (`sample_metadata`) and the folder
(`spatial_input`, `spatial_h5ad_glob`). Those keys no longer exist. Convert such a config with:

```bash
python3 scripts/legacy_to_samplesheet.py old_config.json \
    --out_config new_config.json --out_sheet samplesheet.csv
```

Run it on the machine that has the data: it checks that every h5ad exists (`--no_check` skips the
check and guesses the path). It writes the samplesheet and a copy of the config without the old
keys, with `"input"` pointing at the sheet.

## 3. Reference and deconvolution

| Parameter | Default | Meaning |
|---|---|---|
| `ref_level` | none | Short tag for the annotation level (e.g. `l3`); used in output names. |
| `ref_counts_layer` | `counts` | Where the raw integer counts of the reference are: a `layers[]` name, `X`, or `raw` (`adata.raw`). Checked at run time. |
| `masked_celltypes` | `""` | Comma-separated cell types removed from the reference (e.g. junk and doublet-like labels). |
| `reference_by` | `group` | How many references to train: `group` (one per group, pooling the sc cells of its conditions), `condition` (one per condition), `pooled` (one from all). With `group` and no groups in the metadata it falls back to `condition` with a warning. |
| `reference_conditions` | `{}` | Override which sc `obs['condition']` labels each reference pools, e.g. `{"SCI": ["SCI_10d", "SCI_30d"]}`. Keys must be reference names of the current `reference_by`. |
| `cutoff_celltypes` | 0 | If above 0, a cell type with cell2location abundance below this value in a spot is set to zero in that spot. 0 keeps everything. |
| `manual_celltypes` | `[]` | Cell types analysed in the per-cell-type expression step (`CT_GENE_EXPR_PERCELLTYPE`). Empty means **all** cell types of the reference (after masking). Listing a subset makes that step faster. |
| `sccoda_reference` | `null` | Reference cell type for the scCODA differential abundance. `null` means automatic: the most abundant cell type that is present in every sample (per area and method). A name that is not in the data is replaced by the automatic choice, with a warning. |

## 4. Design: conditions, groups and contrasts

| Parameter | Default | Meaning |
|---|---|---|
| `baseline_group` | none | The group that is the shared time zero of every series (e.g. `healthy` or `SHAM`). It must cover exactly one condition. |
| `group_order` | `[]` | Order of the non-baseline series. The first one is the reference series of the time course and of the cross-group contrasts. |
| `condition_order` | `[]` | Order of conditions. Without groups it must be exactly `[test, ref]`. With groups it orders the baseline contrasts. |
| `contrasts` | `[]` | Explicit list `[[test, ref], ...]`. Empty means derived (see `pipeline.md`, section 0). |

How contrasts are derived when `contrasts` is empty and groups are set: every non-baseline
condition against the baseline condition, plus, per timepoint, every other group against the
first group of `group_order`. With groups `healthy`, `SCI` (10 d, 30 d), `bPAC` (10 d, 30 d) this
gives `SCI_10d_vs_healthy`, `SCI_30d_vs_healthy`, `bPAC_10d_vs_healthy`, `bPAC_30d_vs_healthy`,
`bPAC_10d_vs_SCI_10d`, `bPAC_30d_vs_SCI_30d`.

## 5. Areas

| Parameter | Default | Meaning |
|---|---|---|
| `areas` | `[]` | Area labels analysed, e.g. `["Dorsal_gm", "Ventral_gm"]`. Empty means whole sample (a "whole tissue" analysis). The labels must match the delineation. |
| `delineation_obs_key` | none | `obs` column with the area per spot (h5ad input). Empty means no delineation extraction. |

**Note:** the QC filter option `qc_mad` computes its limits separately for grey-matter and
white-matter classes when area names end in `_gm` / `_wm`, otherwise for all spots together.

## 6. Which parts run

| Parameter | Default | Meaning |
|---|---|---|
| `run_pairwise` | `true` | Per-contrast analyses: CSIDE, area DEGs, per-cell-type expression, enrichment, comparisons. |
| `run_timecourse` | `true` | maSigPro. It runs only with at least 3 distinct `time` values and a `group` for every sample; otherwise it is skipped and the log says why. |
| `run_spatial_qc` | `true` | The QC report. Report only; it never changes the data. |
| `deg_bcv` | `0.4` | Area DEGs (edgeR): the biological coefficient of variation used when a condition has fewer than 2 samples, because edgeR cannot estimate the dispersion then. The p-values are only indicative, and the output table has a `dispersion_source` column (`estimated` or `fixed_bcv_0.4`). `null` skips areas without replicates instead. |

## 7. Spot QC

| Parameter | Default | Meaning |
|---|---|---|
| `qc_low_umi` | 1000 | Spots with fewer UMIs count as "low" in the report and in the `MANY_LOW_SPOTS` flag. |
| `qc_min_counts` | `null` | **Filter**: keep spots with at least this many UMIs. |
| `qc_max_counts` | `null` | Filter: keep spots with at most this many UMIs. |
| `qc_min_genes` | `null` | Filter: keep spots with at least this many detected genes. |
| `qc_max_pct_mito` | `null` | Filter: keep spots with at most this % mitochondrial UMIs (genes named `mt-*`). |
| `qc_mad` | `null` | Filter: drop spots more than N MADs below the median UMI or genes, or above the median % mito, per area class. |

All filters are off unless set, and work with both input routes. Look at the QC report first: a fixed cutoff taken from another
dataset can remove most of a section (see the manuscript's QC section).

## 8. Time course (maSigPro)

Given as one object, all keys optional:

```json
"masigpro": {
  "areas": ["Dorsal_gm", "Medial_gm", "Ventral_gm"],
  "gene_lists": [],
  "degree": 2, "Q": 0.05, "alfa": 0.05, "rsq": 0.4, "k": 9, "test": "nb",
  "spot_min": 0.05, "ct_min": 0.02, "pseudocount": 0.0001
}
```

| Key | Default | Meaning |
|---|---|---|
| `areas` | the global `areas` | Areas for the time course. (`clusters` is the old name.) |
| `gene_lists` | `[]` | Optional files with gene lists to restrict the expression analysis. `gene_list` (top level) is the old single-file form. |
| `degree` | 2 | Polynomial degree of the time profile. |
| `Q` | 0.05 | FDR for the first maSigPro step (`p.vector`). |
| `alfa` | 0.05 | Significance level of the backward variable selection (`T.fit`). |
| `rsq` | 0.4 | Minimum R^2 for a gene or cell type to be reported. |
| `k` | 9 | Number of clusters of temporal profiles (expression only). |
| `test` | `nb` | Global test of the first step for expression: `nb` is maSigPro's own negative-binomial chi-square test; `nb_f` refers the same statistic to an F distribution, which is more conservative with few replicates (the chi-square test treats the dispersion as known). |
| `spot_min` | 0.05 | Abundance: weights below this proportion are set to 0 in each spot. |
| `ct_min` | 0.02 | Abundance: cell types with mean proportion at or below this are dropped. |
| `pseudocount` | 1e-4 | Abundance: added before the CLR transform. |

`baseline_group` and `group_order` (section 4) define the time-course design.

## 9. Output and containers

| Parameter | Default | Meaning |
|---|---|---|
| `outdir` | `./results` | Where results are written (see the folder layout in `pipeline.md`). |
| `container_cell2loc` | `ghcr.io/quiquevb23/cells2spine-cell2loc:latest` | Image for the spatial preparation, QC and cell2location steps. |
| `container_rpy2` | `...cells2spine-rpy2:latest` | scCODA, edgeR and limma steps. |
| `container_cside` | `...cells2spine-r-cside:latest` | RCTD and CSIDE. |
| `container_enrichment` | `...cells2spine-r-enrichment:latest` | GSEA, ORA and maSigPro. |

To test a branch, point the containers at the branch tag, e.g.
`--container_cell2loc ghcr.io/quiquevb23/cells2spine-cell2loc:my-branch`.

## 10. Minimal configs

**Samplesheet, two groups, areas given in the sheet:**

```json
{
  "organism": "mouse",
  "input": "samplesheet.csv",
  "single_cell_ref": "/path/reference.h5ad",
  "ref_label": "celltype",
  "ref_level": "l2",
  "masked_celltypes": "",
  "manual_celltypes": ["Astrocytes", "Microglia", "Neurons"],
  "areas": ["Dorsal", "Ventral"],
  "baseline_group": "ctrl",
  "group_order": ["injury"],
  "reference_by": "condition"
}
```

**Whole tissue, two conditions, no groups:** leave out `areas`, `baseline_group` and
`group_order`, and set `"condition_order": ["injured", "uninjured"]` (test first, reference second).

Common mistakes:

- `-params-file` with two dashes, or `--params-file`: the file is then not read.
- An old config with `sample_metadata` / `spatial_input`: convert it (section 2); the run stops with "No samples" otherwise.
- A samplesheet row with both `spaceranger` and `h5ad`, or neither: give exactly one.
- `group` set for only some samples: set it for all or none.
- `reference_by = group` with a condition that spans several groups: not allowed.
- `condition_order` with more than two entries and no groups or `contrasts`: the run stops.
- A `single_cell_ref` whose `obs['condition']` labels do not match the conditions of the
  samples: set `reference_conditions` to map them.
