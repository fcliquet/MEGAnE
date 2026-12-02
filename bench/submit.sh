#!/bin/bash
# submit.sh <label> <tune|heldout|sample> [...]
# For each sample (by role in samples.tsv, or by name): download its CRAM if missing, then run MEGAnE with
# -keep into $WORK/runs/<label>/<sample>. Job IDs are appended to $WORK/runs/<label>/jobs.tsv.
# Example: bench/submit.sh baseline tune
#          MEGANE_SRC=$WORK/MEGAnE bench/submit.sh proto1 HG00731
set -euo pipefail
BENCH=$(cd "$(dirname "$0")" && pwd)
source "$BENCH/env.sh"
LABEL=$1; shift
mkdir -p "$WORK/logs" "$WORK/runs/$LABEL" "$CRAM_DIR"
sel=" $* "
tail -n +2 "$BENCH/samples.tsv" | while IFS=$'\t' read -r s role pop md5 url; do
  [[ $sel == *" $s "* || $sel == *" $role "* ]] || continue
  dep=()
  if [ ! -s "$CRAM_DIR/$s.final.cram" ] || [ ! -s "$CRAM_DIR/$s.final.cram.crai" ]; then
    f=$(sbatch --parsable $SLURM_OPTS -c 8 --mem=8G -t 24:00:00 -J "fetch_$s" -o "$WORK/logs/%x.%j.out" \
        "$BENCH/fetch_cram.sh" "$url" "$CRAM_DIR/$s.final.cram" "$md5")
    dep=(--dependency=afterok:$f)
    printf "%s\tfetch\t%s\n" "$s" "$f" >> "$WORK/runs/$LABEL/jobs.tsv"
  fi
  m=$(sbatch --parsable $SLURM_OPTS -c 4 --mem=32G -t 12:00:00 "${dep[@]}" --export=ALL \
      -J "megane_${LABEL}_$s" -o "$WORK/logs/%x.%j.out" "$BENCH/run_megane.sh" "$s" "$LABEL")
  printf "%s\tmegane\t%s\n" "$s" "$m" >> "$WORK/runs/$LABEL/jobs.tsv"
  echo "$s ($role, $pop): ${dep[*]:-cram present} megane=$m"
done
