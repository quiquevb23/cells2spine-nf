#!/bin/bash
# Array job: one task per area (Dorsal_gm, Medial_gm, Ventral_gm), each runs the full 15-sample
# set through the end-to-end permutation null on the neuronal gene universe
# (scripts/permutation_endtoend.R). Run from the root of the clone that holds results/singleinput_full:
#   mkdir -p logs; sbatch scripts/run_permutation_endtoend.sbatch
# Needs the old universe files on the HPC (default ~/old_masigpro/MaSigPro_areas_caudal/roi_<area>/
# initial_filtered_genes_<area>.txt); override with UNIVERSE_DIR=..., NPERM=... OUT=... and SAVE_LISTS=1 (keep the gene lists of every shuffle)
# Null for the bPAC-vs-SCI difference only (group labels shuffled within each time point, time fixed):
#   SHUFFLE=within_time NPERM=100 OUT=results/permutation_endtoend_withintime sbatch scripts/run_permutation_endtoend.sbatch
#   (read n_diff: the list size on shuffled labels; n_SCI / n_pvector keep real time effects)
# Afterwards (any node, light):
#   singularity exec $IMG Rscript scripts/permutation_endtoend.R --summarize results/permutation_endtoend \
#     --paper_n Dorsal_gm=147,Medial_gm=63,Ventral_gm=139
#SBATCH --job-name=perm-e2e
#SBATCH --account=gge
#SBATCH --qos=long
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=0-2
#SBATCH --output=logs/perm_e2e_%A_%a.log

module load singularity

AREAS=(Dorsal_gm Medial_gm Ventral_gm)
A=${AREAS[$SLURM_ARRAY_TASK_ID]}
FULL=results/singleinput_full/timecourse/masigpro_expression
SHEET=assets/configs/samplesheet_l3_full.csv
UNIVERSE_DIR=${UNIVERSE_DIR:-$HOME/old_masigpro/MaSigPro_areas_caudal}
NPERM=${NPERM:-20}
OUT=${OUT:-results/permutation_endtoend}
SHUFFLE=${SHUFFLE:-joint}
IMG=$(readlink -f singularity_build_tmp/cache/ghcr.io-quiquevb23-cells2spine-r-enrichment-latest.img)

echo "area $A  universe $UNIVERSE_DIR  nperm $NPERM"
singularity exec -B "$PWD" -B "$(readlink -f "$UNIVERSE_DIR")" "$IMG" \
  Rscript scripts/permutation_endtoend.R \
    --name full --areas "$A" --tmm_dir "$FULL" --sample_metadata "$SHEET" \
    --baseline_group healthy --group_order SCI,bPAC \
    --universe_dir "$UNIVERSE_DIR" --nperm "$NPERM" \
    --cores "$SLURM_CPUS_PER_TASK" --seed $((SLURM_ARRAY_TASK_ID + 1)) --shuffle "$SHUFFLE" \
    --outdir "$OUT" ${SAVE_LISTS:+--save_perm_lists}
