#!/bin/bash
# run_megane.sh <sample> <label>
# One MEGAnE individual call (call_genotype_38, -keep) on $CRAM_DIR/<sample>.final.cram, written to
# $WORK/runs/<label>/<sample>. Submitted by submit.sh, which exports the env.sh variables.
# With MEGANE_SRC set to a checkout of this repository, every *.py of that checkout is bound over the
# image's copy, so Python changes run without rebuilding the image (the compiled .so files stay the image's).
# With MEGANE_SO set to a directory of .so files (built by build_cpp.sh), each one replaces the image's
# cpp/<name>.so; use it alone to test a C++ fix with the image's Python code.
# MEGANE_ARGS adds options to call_genotype_38 (e.g. -no_sva_rescue).
set -euo pipefail
S=$1; LABEL=$2
OUT=$WORK/runs/$LABEL/$S
CRAM=$CRAM_DIR/$S.final.cram
module load apptainer
export APPTAINERENV_PYTHONNOUSERSITE=1   # keep ~/.local Python packages out of the image
# Fixed string-hash seed, so set iteration order in the Python steps cannot vary between runs. On its own
# it did not make v1.0.0.beta reproducible: that came from the repeat k-mer builder reading freed memory
# (fixed in cpp/convert_rep_to_2bit_k11.cpp; use MEGANE_SO with a build from build_cpp.sh).
export APPTAINERENV_PYTHONHASHSEED=${PYTHONHASHSEED:-0}
BIND=(-B /pasteur)
if [ -n "${MEGANE_SRC:-}" ]; then
  for f in "$MEGANE_SRC"/*.py "$MEGANE_SRC"/scripts/*.py; do
    BIND+=(-B "$f:/usr/local/bin/MEGAnE/${f#$MEGANE_SRC/}")
  done
fi
if [ -n "${MEGANE_SO:-}" ]; then
  for f in "$MEGANE_SO"/*.so; do
    BIND+=(-B "$f:/usr/local/bin/MEGAnE/cpp/$(basename "$f")")
  done
fi
mkdir -p "$WORK/runs/$LABEL"
{
  echo "sample=$S label=$LABEL host=$(hostname) start=$(date -Is)"
  echo "sif=$SIF pythonhashseed=$APPTAINERENV_PYTHONHASHSEED"
  echo "megane_src=${MEGANE_SRC:-none} commit=$( [ -n "${MEGANE_SRC:-}" ] && git -C "$MEGANE_SRC" describe --always --dirty || echo image)"
  echo "megane_args=${MEGANE_ARGS:-none}"
  echo "megane_so=${MEGANE_SO:-none} $( [ -n "${MEGANE_SO:-}" ] && cd "$MEGANE_SO" && md5sum *.so | tr '\n' ' ')"
} > "$WORK/runs/$LABEL/$S.run_info.txt"
start=$(date +%s)
apptainer exec "${BIND[@]}" "$SIF" call_genotype_38 -i "$CRAM" -fa "$REF" -mk "$MK" \
  -outdir "$OUT" -sample_name "$S" -p "${SLURM_CPUS_PER_TASK:-4}" -keep ${MEGANE_ARGS:-}
echo "WALL_SECONDS $(( $(date +%s) - start ))" | tee -a "$WORK/runs/$LABEL/$S.run_info.txt"
