#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ "$#" -ne 4 ]; then
    echo 'Usage: run.sh reads.bam ref.fa out.vcf threads' >&2
    exit 2
fi
if [ ! -x "$DIR/caller" ]; then "$DIR/build.sh"; fi
export OMP_NUM_THREADS="$4"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
exec python3 "$DIR/decode.py" "$1" "$2" "$3" "$4"
