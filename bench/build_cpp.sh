#!/bin/bash
# build_cpp.sh <outdir> [name ...]
# Compiles this checkout's htslib-free C++ libraries (default: convert_rep_to_2bit_k11) inside the MEGAnE image (same g++ 6.3 and libstdc++
# as the image's own .so files) into <outdir>, for run_megane.sh with MEGANE_SO=<outdir>.
# extract_discordant.so and extract_unmapped.so need the image's htslib build and are not rebuilt here.
set -euo pipefail
BENCH=$(cd "$(dirname "$0")" && pwd)
source "$BENCH/env.sh"
SRC=$(dirname "$BENCH")
OUT=$1; shift
NAMES=("${@:-convert_rep_to_2bit_k11}")
mkdir -p "$OUT"
module load apptainer
for name in "${NAMES[@]}"; do
  apptainer exec -B /pasteur "$SIF" g++ -shared -fPIC -O2 -o "$OUT/$name.so" "$SRC/cpp/$name.cpp"
done
git -C "$SRC" describe --always --dirty > "$OUT/SOURCE_COMMIT"
md5sum "$OUT"/*.so
