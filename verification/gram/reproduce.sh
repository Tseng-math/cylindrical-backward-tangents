#!/usr/bin/env bash
# Build local binaries and generate all inputs from source.
set -euo pipefail
cd "$(dirname "$0")"
if (( $# > 1 )) || [[ "${1:-}" != "" && "$1" != --smoke ]]; then
    echo "Usage: bash reproduce.sh [--smoke]" >&2
    exit 2
fi
if [[ -n "${GRAM_BUILD:-}" ]]; then
    [[ "$GRAM_BUILD" = /* ]] || { echo 'GRAM_BUILD must be absolute' >&2; exit 2; }
    mkdir -- "$GRAM_BUILD"
    work=$GRAM_BUILD
else
    work=$(mktemp -d "${TMPDIR:-/tmp}/ricci-gram.XXXXXXXX")
    work=$(cd "$work" && pwd)
    trap 'rm -rf -- "$work"' EXIT
fi
echo "Working directory $work"
cp -- *.h *.inc *.cpp *.py build.sh "$work/"
cd "$work"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JOBS=${JOBS:-4}
bash build.sh
python3 -I -u run.py "$@"
