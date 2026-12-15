# cells2spine-nf

> TODO: overview, quick start and citation. Written so far: the container notes below and the two reference pages.

## Documentation

- [docs/pipeline.md](docs/pipeline.md): every step in order, with inputs, outputs, the statistics used and the output folder layout.
- [docs/parameters.md](docs/parameters.md): every parameter, the samplesheet format, example configs.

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
`singularity_build_tmp/cache/`; `-profile docker` uses Docker). Later runs reuse the cache.

### Troubleshooting: the image pull fails

**`FATAL: ... Error writing blob: error happened during read: unexpected EOF`**
The connection to ghcr.io was cut while a multi-GB layer was downloading. This happens on slow or
proxied cluster networks, and Nextflow does not retry a failed pull. Retrying inside the pipeline will not help
if the link keeps dropping. Pull the images once, outside the pipeline, then run as usual:

1. Pull on a machine with a fast, stable connection (for example a workstation or a login node with a good link) and
   copy the `.img` files into the pipeline's cache directory. Nextflow looks for the file name
   `<registry>-<owner>-<image>-<tag>.img`:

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
   # or on Slurm:
   P=$(sbatch --parsable --time=04:00:00 --mem=4G --output=pull_%j.log scripts/pull_images.sh) \
     && sbatch --dependency=afterok:$P run_pipeline.sh
   ```

**`403 Forbidden` / `Requesting bearer token` on a public image**
Expired registry credentials in your environment. Check `env | grep SINGULARITY_DOCKER` and `unset
SINGULARITY_DOCKER_USERNAME SINGULARITY_DOCKER_PASSWORD` (also remove them from `~/.bashrc`). The images are public and need no login.

### Testing a branch

CI builds `main` as `:latest` and any other branch as `:<branch-name>`. To test a branch image, pass for example
`--container_cell2loc ghcr.io/quiquevb23/cells2spine-cell2loc:<branch-name>`.
