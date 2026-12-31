#!/usr/bin/env bash
# Execute the finite calculations in a fresh workspace.
set -euo pipefail
cd "$(dirname "$0")"
if (( $# > 1 )) || [[ "${1:-}" != "" && "$1" != --smoke ]]; then
    echo "Usage: bash run.sh [--smoke]" >&2
    exit 2
fi
python3 -I -c 'import sys; assert sys.version_info >= (3,10) and __debug__'
python3 -I finite.py
python3 -I geometry.py
python3 -I current.py
python3 -I divergence.py
bash gram/reproduce.sh "$@"
