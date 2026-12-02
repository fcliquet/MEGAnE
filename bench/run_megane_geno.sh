#!/bin/bash
# run_megane_geno.sh <sample> <label>
# MEGAnE genotyping only (call_genotype_38 -only_geno -only_ins) on $WORK/geno/<label>/<sample>, which must
# hold the MEI_final_gaussian.bed to genotype (from sva_genotype.py bed). Reads $CRAM_DIR/<sample>.final.cram
# again to limit it to the call sites and compute depth. Uses the same image and options as run_megane.sh.
# -only_geno does not estimate depth or sex, so both are taken from the original run's log
# ($WORK/runs/$RUN_LABEL/<sample>/for_debug.log, RUN_LABEL default kmerfix).
set -euo pipefail
S=$1; LABEL=$2
OUT=$WORK/geno/$LABEL/$S
CRAM=$CRAM_DIR/$S.final.cram
[ -s "$OUT/MEI_final_gaussian.bed" ] || { echo "missing $OUT/MEI_final_gaussian.bed" >&2; exit 1; }
LOG=$WORK/runs/${RUN_LABEL:-kmerfix}/$S/for_debug.log
COV=$(grep -m1 -o 'estimated autosome depth = [0-9]*' "$LOG" | grep -o '[0-9]*$')
SEX=$(grep -m1 -o 'estimated sex = [a-z]*' "$LOG" | awk '{print $NF}')
[ -n "$COV" ] && [ -n "$SEX" ] || { echo "no depth or sex in $LOG" >&2; exit 1; }
module load apptainer
export APPTAINERENV_PYTHONNOUSERSITE=1
export APPTAINERENV_PYTHONHASHSEED=${PYTHONHASHSEED:-0}
start=$(date +%s)
apptainer exec -B /pasteur "$SIF" call_genotype_38 -i "$CRAM" -fa "$REF" -mk "$MK" \
  -outdir "$OUT" -sample_name "$S" -cov "$COV" -sex "$SEX" -p "${SLURM_CPUS_PER_TASK:-4}" -only_geno -only_ins -keep
echo "cov=$COV sex=$SEX WALL_SECONDS $(( $(date +%s) - start ))" | tee "$OUT.run_info.txt"
