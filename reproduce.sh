#!/usr/bin/env bash
# Build the paper in isolation, then execute the verification suite.
set -euo pipefail
cd "$(dirname "$0")"
if (( $# > 1 )) || [[ $# == 1 && "$1" != --smoke ]]; then
    echo "Usage: bash reproduce.sh [--smoke]" >&2
    exit 2
fi
stem=Cylindrical-Backward-Tangents
work=$(mktemp -d "${TMPDIR:-/tmp}/ricci-paper.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
cp "$stem.tex" "$work/"
(
    cd "$work"
    latexmk -norc -pdf -file-line-error -interaction=nonstopmode -halt-on-error "$stem.tex"
    if grep -Eq 'undefined references|undefined citations|multiply defined|Overfull .[hv]box' "$stem.log"; then
        echo "Check unresolved references or overfull boxes in the LaTeX log." >&2
        exit 1
    fi
    test -s "$stem.pdf"
)
cp "$work/$stem.pdf" .
bash verification/run.sh "$@"
