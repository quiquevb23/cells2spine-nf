#!/bin/bash
# Pre-pull the cells2spine container images into the Nextflow Singularity/Apptainer cache.
#
# Use this when the pipeline's own pull fails (e.g. "unexpected EOF" on a slow or proxied network):
# a failed layer download is retried here, and Nextflow then finds the images already cached.
#
#   bash scripts/pull_images.sh                 # all four images, tag "latest"
#   bash scripts/pull_images.sh spatial-qc      # a branch tag
#   bash scripts/pull_images.sh latest cell2loc # only some images (names after the tag)
#
# As a batch job (set your own account / time / partition options):
#   sbatch --time=04:00:00 --cpus-per-task=1 --mem=4G --output=pull_%j.log scripts/pull_images.sh
#   P=$(sbatch --parsable ... scripts/pull_images.sh) && sbatch --dependency=afterok:$P run_pipeline.sh
#
# Environment: CACHE_DIR (default <repo>/singularity_build_tmp/cache, the dir set in nextflow.config),
#              RETRIES (default 3), OWNER (default quiquevb23).

set -u

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CACHE_DIR="${CACHE_DIR:-$REPO_DIR/singularity_build_tmp/cache}"
RETRIES="${RETRIES:-3}"
OWNER="${OWNER:-quiquevb23}"
TAG="${1:-latest}"
shift || true
IMAGES=("$@")
[ ${#IMAGES[@]} -gt 0 ] || IMAGES=(cell2loc rpy2 r-cside r-enrichment)

if command -v singularity >/dev/null 2>&1; then CT=singularity
elif command -v apptainer >/dev/null 2>&1; then CT=apptainer
else echo "neither singularity nor apptainer found (try: module load singularity)"; exit 1; fi

mkdir -p "$CACHE_DIR"
rm -f "$CACHE_DIR"/*.pulling.* 2>/dev/null

# Expired registry credentials make pulls of public images fail with 403.
if [ -n "${SINGULARITY_DOCKER_USERNAME:-}${APPTAINER_DOCKER_USERNAME:-}" ]; then
  echo "note: registry credentials are set in the environment; if a pull fails with 403, unset them"
fi

fail=0
for name in "${IMAGES[@]}"; do
  ref="ghcr.io/${OWNER}/cells2spine-${name}:${TAG}"
  # file name Nextflow looks for: registry-owner-image-tag.img
  out="$CACHE_DIR/ghcr.io-${OWNER}-cells2spine-${name}-${TAG}.img"
  ok=0
  for i in $(seq 1 "$RETRIES"); do
    echo "[$(date +%H:%M:%S)] pulling $ref (attempt $i/$RETRIES)"
    if "$CT" pull -F "$out" "docker://$ref"; then ok=1; break; fi
  done
  if [ "$ok" = 1 ]; then ls -lh "$out"; else echo "FAILED: $ref"; fail=1; fi
done

[ "$fail" = 0 ] && echo "all images cached in $CACHE_DIR" || { echo "some pulls failed"; exit 1; }
