#!/bin/bash
# Array job: one task per area; per-gene evidence for the first paper's bPACvsSCI lists
# (scripts/gene_evidence.R). Run from the root of the clone that holds results/singleinput_full:
#   mkdir -p logs; sbatch scripts/run_gene_evidence.sbatch
# Needs the old list and universe files (default ~/old_masigpro/MaSigPro_areas_caudal/roi_<area>/).
# With the shuffle gene lists (permutation_endtoend.R --save_perm_lists, i.e. SAVE_LISTS=1 on
# run_permutation_endtoend.sbatch) it also reports each gene's chance call rate:
#   PERM_LISTS=results/permutation_endtoend_lists/perm_lists sbatch scripts/run_gene_evidence.sbatch
# Overrides: OLD=... OUT=... PERM_LISTS=...
#SBATCH --job-name=gene-evidence
#SBATCH --account=gge
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --array=0-2
#SBATCH --output=logs/gene_evidence_%A_%a.log

module load singularity

AREAS=(Dorsal_gm Medial_gm Ventral_gm)
A=${AREAS[$SLURM_ARRAY_TASK_ID]}
FULL=results/singleinput_full/timecourse/masigpro_expression
SHEET=assets/configs/samplesheet_l3_full.csv
OLD=${OLD:-$HOME/old_masigpro/MaSigPro_areas_caudal}
OUT=${OUT:-results/gene_evidence}
PERM_LISTS=${PERM_LISTS:-}
IMG=$(readlink -f singularity_build_tmp/cache/ghcr.io-quiquevb23-cells2spine-r-enrichment-latest.img)

PERM_ARG=""
[ -n "$PERM_LISTS" ] && [ -d "$PERM_LISTS" ] && PERM_ARG="--perm_lists $PERM_LISTS"
echo "area $A  old $OLD  perm_lists '${PERM_LISTS}'"

singularity exec -B "$PWD" -B "$(readlink -f "$OLD")" "$IMG" \
  Rscript scripts/gene_evidence.R \
    --area "$A" --tmm_dir "$FULL" --sample_metadata "$SHEET" \
    --baseline_group healthy --group_order SCI,bPAC \
    --list_file "$OLD/roi_$A/output_sig_pvalues_bPACvsSCI_$A.txt" \
    --universe_file "$OLD/roi_$A/initial_filtered_genes_$A.txt" \
    $PERM_ARG --outdir "$OUT"
