# Pipeline reference: what every step does

This page follows the workflow in `main.nf` from the inputs to the outputs. For every step you
get: what goes in, what comes out, which container runs it, and what is computed. The parameter
names (`reference_by`, `areas`, ...) are explained in [parameters.md](parameters.md).

Everything below was checked against the code in `main.nf`, `modules/*.nf` and `bin/*`. Where the
code has a behaviour you might not expect, it is marked **Note**.

## Overview

```
                  ONE RUN (whole dataset)
 inputs ──► PREPARE_SPATIAL ──► SPATIAL_QC ──► (report only)
                  │
                  ▼
        EXTRACT_SPATIAL_INPUTS ──► counts/, coords/, delineation/
                  │
 single-cell ─────┼──► CELL2LOC_REFERENCE (one per reference) ──► signatures + RCTD reference
 reference        │                │
                  └──► CELL2LOC_MAP (one per sample) ◄──────────┘

                  PER CONTRAST (e.g. SCI_10d_vs_healthy)
 CSIDE (RCTD + CSIDE) ──► CT_GENE_EXPR_PERCELLTYPE ──► CT_GENE_EXPR_ENRICHMENT
        └──────────────────► CSIDE_ENRICHMENT
 DEG_AREA_PIPELINE ─────► DEG_AREA_ENRICHMENT
 all of the above ──────► COMPARE_CELL2LOC_RCTD

                  TIME COURSE (needs >= 3 timepoints and groups)
 MASIGPRO_EXPRESSION        MASIGPRO_ABUNDANCE (rctd and cell2loc)
```


Resources and containers per step are set by labels in `nextflow.config` (`process_low`,
`process_medium`, `process_high`, `process_cell2loc_map`). Containers: `cell2loc` (Python,
cell2location, scanpy), `rpy2` (Python + R through rpy2: edgeR, limma, scCODA), `r-cside` (R:
spacexr/RCTD, CSIDE), `r-enrichment` (R: clusterProfiler, ReactomePA, maSigPro).

---

## 0. Reading the config (before any process runs)

`main.nf` first validates the parameters against `nextflow_schema.json`, then derives:

- **Samples and metadata**, from the samplesheet (`--input`): one row per sample, with a
  Space Ranger folder or an h5ad. Without `input` the run stops.
- **Contrasts** (`deriveContrasts`), a list of `[test, ref]` pairs:
  1. If `contrasts` is set, it is used as given.
  2. Else, if samples have a `group` and `baseline_group` is set: every condition against the
     baseline condition (e.g. `SCI_10d_vs_healthy`), plus, at each timepoint, every other group
     against the first group of `group_order` (e.g. `bPAC_10d_vs_SCI_10d`).
  3. Else `condition_order` must be exactly `[test, ref]`.
- **Deconvolution references** from `reference_by`: one per `group`, one per `condition`, or a
  single `pooled` reference. `reference_conditions` can override which single-cell
  `obs['condition']` labels each reference pools.
- Whether the **time course** runs: `run_timecourse` is true, at least 3 distinct `time` values
  exist, and every sample has a `group`. Otherwise it is skipped and the log says why.

Startup lines in the Nextflow log show the result, for example
`Deconvolution references (reference_by = group): healthy <- sc healthy, SCI <- sc SCI_10d+SCI_30d`
and `Pairwise contrasts (test_vs_ref): ...`. Check them first on every run.

---

## 1. PREPARE_SPATIAL

- **Module / script:** `modules/prepare_spatial.nf`, `bin/prepare_spatial.py`. Container: cell2loc.
  One task per sample.
- **In:** per sample, one of a Space Ranger `outs/` folder or an `.h5ad` with raw counts, and
  optionally a delineation CSV (`barcode, area`).
- **Out:** `<outdir>/prepared_spatial/<sample>/outs/matrices/<sample>.h5ad`, the layout all later
  steps read. It holds raw counts in `X` and `layers['counts']`, spot coordinates, the images, and
  the area per spot in `obs['manual_delineation']`.
- **What it does:**
  - With a delineation CSV only the listed spots are kept (crop) and their area is stored.
  - Without one, all tissue spots are kept and analysed as whole tissue.
  - With an `.h5ad` that already has the areas in an obs column, `delineation_obs_key` names it.
  - Optional spot filters (all off by default): `qc_min_counts`, `qc_max_counts`, `qc_min_genes`,
    `qc_max_pct_mito`, `qc_mad`. Removed spots per criterion are written to
    `<sample>/qc_filter_summary.tsv`. The QC metrics use the full gene set.
- **Note:** in `qc_filter_summary.tsv` the `removed_any` row's `n_spots` is the number of spots
  left after filtering, while the other rows show the number before.

## 2. SPATIAL_QC (report only)

- **Module / script:** `modules/spatial_qc.nf`, `bin/spatial_qc.py`. Container: cell2loc.
  One task for all samples. Skipped if `run_spatial_qc = false`.
- **In:** all prepared sample folders and the sample metadata (to order and colour the plots).
- **Out:** `<outdir>/spatial_qc/`:
  - `qc_per_sample.csv`: spots, median UMI, median genes, median % mito, number and percent of
    low-UMI spots, and a `flag`.
  - `qc_per_sample_area.csv`, `qc_thresholds_per_matter.csv`, `qc_spots.csv.gz` (every spot).
  - `plots/`: `summary_per_sample.png`, `umi_by_matter.png`, `umi_per_area_heatmap.png`,
    `grid_*.png`, one `<sample>_qc.png` per sample.
- **Flags:** `LOW_DEPTH` when the sample's median UMI is below half the median across samples;
  `MANY_LOW_SPOTS` when more than 20% of its spots have fewer than `qc_low_umi` (default 1000)
  UMIs.
- **Note:** nothing downstream reads this output. It cannot change results or invalidate cached
  tasks. It never removes spots; filtering is a separate, optional step (see 1).

## 3. EXTRACT_SPATIAL_INPUTS

- **Module / scripts:** `modules/extract_spatial_inputs.nf`, `bin/conversor.py`,
  `bin/extract_delineation.py`. Container: cell2loc.
- **In:** all sample folders, the sample names, the delineation key, the `.h5ad` glob.
- **Out:** `<outdir>/extracted/`:
  - `counts/<sample>_counts.csv` (genes x spots, raw counts)
  - `coords/<sample>_coords.csv` (spot coordinates)
  - `delineation/<sample>_manual_delineation.csv` (barcode and area), only if areas are configured.
- **What it does:** converts the AnnData files to the plain tables that the R steps (RCTD, CSIDE,
  maSigPro) read.

## 4. CELL2LOC_REFERENCE (one per reference)

- **Module / scripts:** `modules/cell2loc_owndata.nf`, `bin/cell2loc_owndata.py --mode reference`,
  `bin/conversor_ref.py`, `bin/ref_counts.py`. Container: cell2loc. Label `process_high`, with
  32 GB x attempt memory on Slurm.
- **In:** reference name, the single-cell `obs['condition']` labels it pools, the single-cell
  `.h5ad`, `ref_label`, `masked_celltypes`, `ref_counts_layer`.
- **Out:**
  - `<outdir>/cell2location_map/reference_signatures_<ref>/` (trained model, `sc.h5ad`, ELBO plot)
  - `<outdir>/data/reference_<ref>/` (the same reference converted for RCTD and CSIDE).
- **What it does:**
  1. Takes the raw counts of the reference cells of the pooled conditions and removes masked cell
     types.
  2. Drops mitochondrial genes (names starting `MT-`), then filters genes with cell2location's
     `filter_genes` (`cell_count_cutoff = 5`, `cell_percentage_cutoff2 = 0.15`,
     `nonz_mean_cutoff = 1.2`).
  3. Trains cell2location's `RegressionModel` (`batch_key = 'sample'`, `labels_key = ref_label`,
     350 epochs, CPU) and exports the per-cell-type expression signatures (quantiles
     q05/q50/q95/q0001).
- **Note:** the reference is skipped if a finished `sc.h5ad` already exists in the output folder.

## 5. CELL2LOC_MAP (one per sample)

- **Module / script:** `modules/cell2loc_owndata.nf`, `bin/cell2loc_owndata.py --mode map`.
  Container: cell2loc. Label `process_cell2loc_map` (16 GB x attempt; retried on out-of-memory).
- **In:** the sample's reference signatures (chosen by that sample's condition through
  `reference_by`), the spatial data, `cutoff_celltypes`.
- **Out:** `<outdir>/cell2location_map/<sample>/` (including `<sample>_cell2loc_weights.csv`, the
  per-spot cell-type abundances) and `<outdir>/Plots/Cell2loc/<sample>/` (ELBO and spatial plots).
- **What it does:**
  1. Keeps the genes shared between the spatial data and the signatures.
  2. Trains `Cell2location` with `N_cells_per_location = 8`, `detection_alpha = 20`, 7000 epochs,
     full batch, CPU, then samples the posterior (1000 samples).
  3. Uses the **q05** (5th percentile) abundance as the spot weight. If `cutoff_celltypes > 0`,
     a cell type with abundance below it in a spot is set to zero in that spot. The default 0
     keeps everything.
  4. Writes the expected per-cell-type gene expression for each spot, with zeroed cell types
     zeroed (used by step 8), and runs cell2location's co-location (NMF) analysis with plots.

## 6. CSIDE (one per contrast)

- **Module / script:** `modules/cside.nf`, `bin/CSIDE.R`. Container: r-cside, 48 GB.
- **In:** the contrast, the cell2location maps, coordinates, delineation, the RCTD reference(s)
  of the two conditions, the cell-type parameters.
- **Out:** `<outdir>/contrasts/<contrast>/RCTD/<sample>/` (RCTD weights, per-cell-type expression)
  and `<outdir>/contrasts/<contrast>/CSIDE/<area>/` (differential expression per cell type).
- **What it does:**
  1. Filters the reference genes (same idea as cell2location's gene filter).
  2. Runs **RCTD** (full doublet mode) on every sample of the contrast.
  3. Per sample and area, keeps the cell types that pass a presence filter, then runs
     **CSIDE** (intercept model, `cell_type_threshold = 0`, `weight_threshold = 0.1`) to get
     cell-type-specific expression estimates.
  4. Compares the two conditions with **limma** on the per-sample estimates (quantile
     normalisation, BH-adjusted p-values), one table per cell type and area.
- **Note:** RCTD is rerun for every contrast, even though RCTD weights per sample do not change.
  `MASIGPRO_ABUNDANCE` uses the first copy of each sample's weights.

## 7. DEG_AREA_PIPELINE (one per contrast)

- **Module / scripts:** `modules/deg_area_pipeline.nf`, `bin/DEG_areas_pipeline.py`,
  `bin/VolcanoPlot_DEG_pipeline.py`. Container: rpy2.
- **Out:** `<outdir>/contrasts/<contrast>/DEA_areas_good/<area>/DEA_<area>_pseudobulk.csv`
  (columns `gene, logFC, logCPM, PValue, adj.P.Val`), violin plots of top genes, volcano plots.
- **What it does:** per area, sums raw counts over all spots of each sample (pseudobulk), then
  runs **edgeR**: `filterByExpr`, library-size normalisation, `estimateDisp`, `exactTest`. The
  FDR is reported as `adj.P.Val`.
- **Note:** with fewer than 2 samples in some condition edgeR cannot estimate the dispersion.
  The script then uses a **fixed biological CV** (`deg_bcv`, default 0.4). The p-values in that
  case are not real statistics: a 1-vs-1 test run gives results, but they should not be
  interpreted. Such tables carry `dispersion_source = fixed_bcv_0.4` (replicated ones say
  `estimated`). With `deg_bcv = null` these areas are skipped instead.
- **Note:** an area with fewer than 2 samples with non-zero counts is skipped.

## 8. CT_GENE_EXPR_PERCELLTYPE (one per contrast)

- **Module / script:** `modules/ct_gene_expr_percelltype.nf`, `bin/ct_gene_expr.py`.
  Container: rpy2.
- **In:** the contrast, the cell2location results (expected per-cell-type expression per spot),
  the CSIDE results, `manual_celltypes`.
- **Out:** `<outdir>/contrasts/<contrast>/CT_Gene_expr/<area>/...` (limma tables per cell type).
- **What it does:** for each cell type and area, and each sample, takes the mean per gene of the
  cell2location expected expression over the spots where the cell type is present
  (`gene_expr_ct_mean`), filters, and tests the condition
  with **limma** (log2 with a pseudocount of 1e-3, `eBayes` with trend, BH). A cell type must
  pass: at least 5% of the area's spots with weight >= 0.1, and a maximum weight >= 0.2 or a
  median weight >= 0.05.
- **Cell types:** `manual_celltypes`, or all cell types that have expression files when it is
  empty.
- **Note:** the test needs at least 2 samples per condition. Otherwise that area and cell type
  are skipped, so `CT_Gene_expr` can be empty.

## 9. Enrichment: CT_GENE_EXPR_ENRICHMENT, DEG_AREA_ENRICHMENT and CSIDE_ENRICHMENT

- **Module / scripts:** `modules/*_enrichment.nf`, `bin/GSEA.R`, `bin/ORA.R`. Container:
  r-enrichment. `organism` (rat, mouse or human) selects the OrgDb, KEGG and Reactome annotation.
- **Out:** a `FunctionalEnrichment/GSEA` and `FunctionalEnrichment/ORA` folder next to the DEG
  tables they came from (for `CSIDE_ENRICHMENT`: `contrasts/<contrast>/CSIDE/FunctionalEnrichment`).
- **CSIDE_ENRICHMENT** runs the same two scripts on the CSIDE cell-type tables. They read the CSIDE
  columns directly (`Z` is used as `logFC`, `padj` as `adj.P.Val`).
- **GSEA:** ranks genes by `logFC` (for CSIDE tables the Z statistic is used as `logFC`) and runs `gseGO`,
  `gseKEGG` and Reactome GSEA (`minGSSize = 5`, `maxGSSize = 1000`, `pvalueCutoff = 0.1`).
- **ORA:** takes genes with adjusted p < 0.05, split into up (logFC > 0) and down (logFC < 0),
  and runs `enrichGO`, `enrichKEGG` and `enrichPathway` (`pvalueCutoff = 0.05`).
- **Note:** KEGG needs internet access from the compute node. If it is unreachable, that step is
  skipped with a message and the others continue.
- **Note:** with 0 significant genes (for example few replicates) the ORA tables are empty.

## 10. COMPARE_CELL2LOC_RCTD (one per contrast)

- **Module / scripts:** `modules/compare_cell2loc_rctd.nf`, `bin/differential_abundance_.py`,
  `bin/compare_cell2loc_rctd.py`, `bin/compare_gene_expr.py`, `bin/compare_DEGs.py`,
  `bin/compare_FE.py`, `bin/plot_global_FE_heatmaps.py`. Container: rpy2, 32 GB.
- **Out:** `<outdir>/contrasts/<contrast>/Plots/Comparisons/{DA, PieCharts, Gene_Expr, DEGs, FEs}`.
- **What it does:** compares the two deconvolution methods (cell2location and RCTD, same
  reference) on the same data:
  - `PieCharts`: cell-type proportions per sample.
  - `DA`: spot-level differential abundance with **scCODA** per area and method (needs the
    delineation). Hamiltonian Monte Carlo, 20,000 samples after 5,000 burn-in, covariates
    `condition` and `sample`.
  - `Gene_Expr`, `DEGs`, `FEs`: agreement of gene expression, DEG lists (logFC scatter with
    Spearman correlation, Venn diagrams of top genes) and Reactome enrichment (Jaccard overlap).
- **scCODA reference cell type:** `sccoda_reference` if given. Otherwise it is chosen
  automatically per area and method: the most abundant cell type present in every sample (scCODA
  needs a reference that is not missing anywhere). The chosen name is printed in the task log.
- **Note:** the spot-level scCODA treats spots as observations, so it is pseudoreplicated. Treat
  it as secondary to the per-animal abundance analysis of step 11.
- **Enrichment comparison:** the CSIDE side comes from `CSIDE_ENRICHMENT` (GSEA and ORA on the
  CSIDE tables, step 9), so `compare_FE.py` has both sides.

## 11. Time course: MASIGPRO_EXPRESSION and MASIGPRO_ABUNDANCE

Runs only with at least 3 distinct timepoints and a `group` per sample. The design (series,
shared time zero, reference series) comes from the sample metadata: `baseline_group` is the
shared time zero of every series and the first entry of `group_order` is the reference series.

- **MASIGPRO_EXPRESSION** (`bin/masigpro_expression.R`, container r-enrichment). Per area:
  pseudobulk counts per sample, `filterByExpr` and TMM normalisation, then **maSigPro** on the
  rounded TMM-CPM with a negative-binomial GLM (degree 2, `p.vector` with BH `Q`, `T.fit`
  backward with `alfa`, `get.siggenes` with R^2 > `rsq`). By default this is maSigPro's own
  chi-square test (`test: nb`); `test: nb_f` refers the same statistic to an F distribution,
  which is more conservative with few replicates. Significant genes are clustered into
  temporal profiles (`k`). Optional gene lists restrict the genes tested.
- **MASIGPRO_ABUNDANCE** (`bin/masigpro_abundance.R`, one run for `rctd` and one for `cell2loc`).
  Per area: per-spot weights are turned into proportions (values below `spot_min` set to 0),
  averaged per sample, cell types with mean proportion <= `ct_min` are dropped, then the **CLR**
  transform (pseudocount) and maSigPro with a Gaussian model. Output includes log2 fold changes
  against the baseline per group and time, heatmaps and CLR trajectories.
- **Out:** `<outdir>/timecourse/masigpro_expression/` and
  `<outdir>/timecourse/masigpro_abundance/{rctd,cell2loc}/`.
- **Note:** without pairwise analysis (`run_pairwise = false`) there are no RCTD weights, so only
  the cell2location abundance runs.

---

## Output folder at a glance

```
<outdir>/
  prepared_spatial/<sample>/outs/matrices/<sample>.h5ad     (samplesheet input)
  spatial_qc/                                               qc_per_sample.csv, plots/
  extracted/{counts,coords,delineation}/
  cell2location_map/reference_signatures_<ref>/  and  <sample>/
  data/reference_<ref>/
  Plots/Cell2loc/<sample>/
  contrasts/<test>_vs_<ref>/
      RCTD/  CSIDE/  CSIDE/FunctionalEnrichment/
      CT_Gene_expr/<area>/   and  CT_Gene_expr/FunctionalEnrichment/
      DEA_areas_good/<area>/  and  DEA_areas_good/FunctionalEnrichment/
      Plots/Comparisons/{DA,PieCharts,Gene_Expr,DEGs,FEs}
  timecourse/{masigpro_expression, masigpro_abundance/{rctd,cell2loc}}
```

## Where to look when a step fails

- Nextflow log: `logs/nextflow_<jobid>.log`. The failing task prints its work dir.
- In that work dir: `.command.sh` (what ran), `.command.err` (the error), `.command.run`
  (the Slurm request).
- `Rscript: command not found` or `python3: command not found` means the container or a bind
  mount is wrong. `exit 137/140` is an out-of-memory kill (cell2location steps retry
  automatically with more memory).
- Reruns: `-resume` reuses finished tasks. The task hash includes the container name and the
  scripts a task calls, so changing a script re-runs only the steps that use it.
