#!/bin/bash
# Download the R6/2 Huntington's disease mouse brain dataset (Burns et al., Neuron 2025)
# from GEO: Visium spatial GSE285858 and matched 10x FLEX snRNA-seq GSE284468.
#
# Run as a batch job, NOT on the login node (the two archives are large):
#   sbatch --account=gge --qos=short --time=04:00:00 --cpus-per-task=1 --mem=2G \
#          --output=logs/download_r62_%j.log assets/datasets/r62_hd/download_r62_hd.sh
#
# Environment: DEST (default /storage/gge/Quique/Cells2SpineData/r62_hd)

set -eu

DEST="${DEST:-/storage/gge/Quique/Cells2SpineData/r62_hd}"
BASE="https://ftp.ncbi.nlm.nih.gov/geo/series"
declare -A SERIES=( [spatial]="GSE285nnn/GSE285858/suppl/GSE285858_RAW.tar"
                    [snrna]="GSE284nnn/GSE284468/suppl/GSE284468_RAW.tar" )

mkdir -p "$DEST"
for kind in spatial snrna; do
  out="$DEST/$kind"; mkdir -p "$out"
  tarball="$out/$(basename "${SERIES[$kind]}")"
  echo "[$(date +%T)] $kind: downloading ${SERIES[$kind]}"
  for attempt in 1 2 3 4; do                       # -c resumes a partial file
    wget -c -q --show-progress -O "$tarball" "$BASE/${SERIES[$kind]}" && break
    echo "attempt $attempt failed, retrying"; sleep 30
  done
  [ -s "$tarball" ] || { echo "ERROR: $kind download failed"; exit 1; }
  tar -tf "$tarball" >/dev/null                    # fails here if the archive is truncated
  tar -xf "$tarball" -C "$out"
  echo "[$(date +%T)] $kind: $(ls "$out" | wc -l) files in $out"
done

echo "spatial samples (expect 16): $(ls "$DEST/spatial"/*_matrix.mtx.gz | wc -l)"
echo "snRNA-seq libraries (expect 18): $(ls "$DEST/snrna"/*_counts.csv.gz | wc -l)"
echo "done: $DEST"
