#!/bin/bash
# Array job: one task per sample set (full, flagged_dropped, draw_01 ... draw_10).
# Run from the root of the clone that holds results/singleinput_full:
#   mkdir -p logs; sbatch scripts/run_permutation_pvector.sbatch
# Variant (default nb_fixed = pipeline; results go to results/permutation_pvector[_<variant>]):
#   VARIANT=nb_est sbatch --array=0,1 scripts/run_permutation_pvector.sbatch   # full + flagged_dropped
#   VARIANT=gaussian sbatch --array=0,1 scripts/run_permutation_pvector.sbatch
# Afterwards (any node, light):
#   singularity exec $IMG Rscript scripts/permutation_pvector.R --summarize results/permutation_pvector
#SBATCH --job-name=perm-pvector
#SBATCH --account=gge
#SBATCH --qos=short
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --array=0-11
#SBATCH --output=logs/perm_pvector_%A_%a.log

module load singularity

FULL=results/singleinput_full/timecourse/masigpro_expression
SENS_ROOT=$(readlink -f ../cells2spine-nf-spatialqc)
SENS=$SENS_ROOT/results/sensitivity_no_flagged/timecourse/masigpro_expression
DRAWS=results/sensitivity_random_v2
SHEET=assets/configs/samplesheet_l3_full.csv
VARIANT=${VARIANT:-nb_fixed}
OUT=results/permutation_pvector
[ "$VARIANT" != "nb_fixed" ] && OUT=results/permutation_pvector_$VARIANT
NPERM=${NPERM:-10}
IMG=$(readlink -f singularity_build_tmp/cache/ghcr.io-quiquevb23-cells2spine-r-enrichment-latest.img)

NAMES=(full flagged_dropped)
DIRS=("$FULL" "$SENS")
for d in $(ls -d $DRAWS/draw_* | sort); do
  NAMES+=("$(basename $d)")
  DIRS+=("$d/masigpro_expression")
done

i=$SLURM_ARRAY_TASK_ID
if [ "$i" -ge "${#NAMES[@]}" ]; then echo "no set $i"; exit 0; fi
echo "set ${NAMES[$i]}  <-  ${DIRS[$i]}  (nperm=$NPERM, variant=$VARIANT)"

singularity exec -B "$PWD" -B "$SENS_ROOT" "$IMG" \
  Rscript scripts/permutation_pvector.R \
    --name "${NAMES[$i]}" --tmm_dir "${DIRS[$i]}" \
    --sample_metadata "$SHEET" \
    --baseline_group healthy --group_order SCI,bPAC \
    --variant "$VARIANT" --nperm "$NPERM" --cores "$SLURM_CPUS_PER_TASK" --seed $((i + 1)) \
    --outdir "$OUT"
