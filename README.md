# cells2spine-nf

[![Stub-run CI](https://github.com/quiquevb23/cells2spine-nf/actions/workflows/ci.yml/badge.svg)](https://github.com/quiquevb23/cells2spine-nf/actions/workflows/ci.yml)
[![Container builds](https://github.com/quiquevb23/cells2spine-nf/actions/workflows/build-containers.yml/badge.svg)](https://github.com/quiquevb23/cells2spine-nf/actions/workflows/build-containers.yml)

End-to-end Nextflow (DSL2) pipeline for spatial transcriptomics (10x Visium). It takes Space Ranger
outputs or `.h5ad` files plus a single-cell reference and runs spot QC, cell-type deconvolution,
differential expression, functional enrichment and time-course analysis in one reproducible run.

Built for the Cells2Spine project (spinal cord injury, I2SysBio, CSIC–UV) and used on rat and public
mouse datasets.

> **Status: under active development.** The workflow runs end to end on real data (on a Slurm cluster
> with Singularity) and in CI in stub mode. Interfaces may still change. See the [roadmap](#roadmap)
> and the [known limitations](#known-limitations).

## What it does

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

| Step | Tools |
|---|---|
| Input preparation, optional spot filtering by region and QC thresholds | scanpy, AnnData |
| QC report per sample and region | Python (report only, never removes spots) |
| Cell-type deconvolution with a single-cell reference | cell2location, RCTD (spacexr) |
| Cell-type-specific differential expression | C-SIDE |
| Region-level differential expression | edgeR / limma |
| Functional enrichment | clusterProfiler, ReactomePA |
| Time-course expression and abundance | maSigPro |
| Agreement between deconvolution methods | Python / R |

Contrasts and deconvolution references are derived from the samplesheet metadata; the log prints them
at start-up so each run can be checked before any job is submitted.

## Quick start

Requirements: [Nextflow](https://www.nextflow.io/) (developed and tested with 25.10.2; the config requires
≥ 24.04), which needs Java 17 or newer, plus Docker or Singularity/Apptainer for real runs. The stub test
below needs only Nextflow. If you have neither yet:

```bash
sudo apt install -y openjdk-17-jre-headless      # or: conda install -c conda-forge openjdk=17
curl -s https://get.nextflow.io | bash && mv nextflow ~/bin/   # then make sure ~/bin is on your PATH
```

**1. Check that it works on your machine (no data, no containers).** This is the same
test that CI runs on every push:

```bash
git clone https://github.com/quiquevb23/cells2spine-nf.git
cd cells2spine-nf
nextflow run main.nf -stub-run -profile stub \
  -params-file tests/configs/test_l3_stub_samplesheet.json \
  --outdir results_stub
```

Stub mode replaces every tool with a placeholder that creates the expected output files, so it checks
the wiring (channels, contrasts, process connections) and not the statistics. The test inputs in
`tests/fixtures/` come with the clone and are empty placeholder files that the stub never reads. The test
samplesheet has two time points, so the time-course analysis (maSigPro, which needs at least three) is
skipped. The first run downloads
the `nf-schema` plugin, so it needs internet access.

**2. Run on your data.**

```bash
# local machine with Docker (default profile)
nextflow run main.nf \
  -params-file my_config.json --input samplesheet.csv --outdir results

# Slurm cluster with Singularity
nextflow run main.nf -profile slurm \
  -params-file my_config.json --input samplesheet.csv --outdir results
```

The `slurm` profile contains the settings of the cluster this was developed on (`--account=gge`,
`--qos=short|long`, in `nextflow.config`). Change them to your own account and queues before using it.
Cell2location is memory- and CPU-hungry (it runs on CPU here); see `nextflow.config` for the resources
per process label.

Parameters are validated against `nextflow_schema.json` before anything runs, so a wrong type, a missing
required parameter or a missing path stops the run with a message (`nextflow run main.nf --help` lists
them). Four parameters are required: `input` (samplesheet), `single_cell_ref`, `ref_label` and
`organism` (`rat`, `mouse` or `human`). The configs and samplesheets in `assets/configs/` are templates
from the Cells2Spine project: their data paths are placeholders (`/path/to/...`) that you replace with your
own. The data themselves are not distributed with the repository. The config and samplesheet used by CI
are in `tests/`.

## Input

One row per spatial sample. Each row points to a Space Ranger folder or an `.h5ad`, and a run can mix both.

```csv
sample,condition,time,group,spaceranger,h5ad,delineation
sp16,healthy,0,healthy,,data/sp16.h5ad,data/sp16_areas.csv
sp19,SCI_10d,10,SCI,,data/sp19.h5ad,data/sp19_areas.csv
```

The single-cell reference is an `.h5ad` with a cell-type column (`ref_label`), a `sample` column and an
`obs['condition']` column. `time` and `group` are needed only for the time-course analysis. All columns
and parameters are described in [docs/parameters.md](docs/parameters.md).

## Output

Results are written under `--outdir`: prepared spatial objects, QC tables and plots, cell-type abundances
(cell2location and RCTD), differential expression tables per contrast and cell type, enrichment results
and time-course clusters. The full folder layout is in [docs/pipeline.md](docs/pipeline.md).

## Testing and CI

- **Stub-run CI** (`ci.yml`): on every push and pull request to `main`, GitHub Actions runs the whole
  workflow in `-stub-run` mode with two configurations and placeholder fixtures in `tests/`. This checks
  that channels, contrasts and process wiring work end to end. It does not run the tools themselves, and
  it does not exercise the time-course branch.
- **Container builds** (`build-containers.yml`): CI builds the four images and publishes them to GHCR
  (`main` → `:latest`, other branches → `:<branch-name>`).
- Unit-level tests (nf-test) are on the roadmap.

## Documentation

- [docs/pipeline.md](docs/pipeline.md): every step in order, with inputs, outputs, the statistics used and
  the output folder layout.
- [docs/parameters.md](docs/parameters.md): every parameter, the samplesheet format and example configs.

## Known limitations

- **Time-course gene lists are exploratory with few replicates.** maSigPro's global test (`p.vector`,
  negative binomial) compares the deviance with a chi-square distribution, treating the dispersion as known.
  With three replicates per group this is anti-conservative: in shuffled-label tests it called hundreds of genes
  after the sample labels were permuted. The pipeline keeps maSigPro's test as the default (`masigpro.test: nb`)
  so results match maSigPro; `masigpro.test: nb_f` refers the same statistic to an F distribution and stayed
  calibrated in those tests. The permutation and spike-in scripts are in `scripts/permutation_*.R` on the
  `replicate-variance` branch.
- With fewer than three replicates per time point, maSigPro results were unstable across sample subsets.
- Tested on a Slurm cluster with Singularity only; the Docker profile and cloud executors are untested on
  full data.

## Containers

All software runs in containers hosted on the GitHub Container Registry (public, no login needed):

| image | used by | size as a Singularity `.img` |
|---|---|---|
| `ghcr.io/quiquevb23/cells2spine-cell2loc` | spatial preparation, QC, cell2location | 2.8 GB |
| `ghcr.io/quiquevb23/cells2spine-rpy2` | scCODA / abundance | 2.4 GB |
| `ghcr.io/quiquevb23/cells2spine-r-cside` | RCTD / C-SIDE | 1.4 GB |
| `ghcr.io/quiquevb23/cells2spine-r-enrichment` | enrichment, maSigPro | 3.9 GB |

About 10.5 GB in total for the four images.

Nextflow pulls each image on first use (`-profile slurm` uses Singularity/Apptainer and caches the images in
`singularity_build_tmp/cache/`; the default profile uses Docker). Later runs reuse the cache.

### Troubleshooting: the image pull fails

**`FATAL: ... Error writing blob: error happened during read: unexpected EOF`**
The connection to ghcr.io was cut while a multi-GB layer was downloading. This happens on slow or
proxied cluster networks, and Nextflow does not retry a failed pull. Retrying inside the pipeline will not help
if the link keeps dropping. Pull the images once, outside the pipeline, then run as usual:

1. Pull on a machine with a fast, stable connection and copy the `.img` files into the pipeline's cache
   directory. Nextflow looks for the file name `<registry>-<owner>-<image>-<tag>.img`:

   ```bash
   singularity pull ghcr.io-quiquevb23-cells2spine-cell2loc-latest.img \
       docker://ghcr.io/quiquevb23/cells2spine-cell2loc:latest
   # repeat for rpy2, r-cside and r-enrichment, then copy to <pipeline dir>/singularity_build_tmp/cache/
   ```

2. Or use the helper script, which pulls all four images into the cache and retries a failed download
   (3 attempts per image; set `RETRIES=` to change). Run it directly or as a batch job, and start the
   pipeline only if it succeeds:

   ```bash
   bash scripts/pull_images.sh                 # tag "latest"; add a tag or image names as arguments
   # or on Slurm, then start your own pipeline job script once it has finished:
   sbatch --time=04:00:00 --mem=4G --output=pull_%j.log scripts/pull_images.sh
   ```

**`403 Forbidden` / `Requesting bearer token` on a public image**
Expired registry credentials in your environment. Check `env | grep SINGULARITY_DOCKER` and `unset
SINGULARITY_DOCKER_USERNAME SINGULARITY_DOCKER_PASSWORD` (also remove them from `~/.bashrc`). The images are
public and need no login.

### Testing a branch

CI builds `main` as `:latest` and any other branch as `:<branch-name>`. To test a branch image, pass for example
`--container_cell2loc ghcr.io/quiquevb23/cells2spine-cell2loc:<branch-name>`.

## Roadmap

- nf-test tests for the main modules
- Deposit the prepared public mouse dataset (Tabulae Paralytica) on Zenodo so the public example can be run
- Cloud execution profiles (AWS Batch / Google Batch) and a Seqera Platform launch configuration
- Move site-specific Slurm settings (account, QOS) into a separate config file
- Closer alignment with the nf-core template (module structure, linting)

## Author

Quique Vidal Beneyto ([@quiquevb23](https://github.com/quiquevb23)), PhD student in Bioinformatics,
I2SysBio (CSIC–UV), València.
