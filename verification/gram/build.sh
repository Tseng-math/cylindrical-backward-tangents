#!/usr/bin/env bash
# Build on the machine that runs the search. Assertions are part of the verifier.
set -euo pipefail
: "${CXX:=g++}"
"$CXX" --version
python3 --version
python3 -I limits.py
python3 -I shape.py
if [[ -n "${LAPACK:-}" ]]; then
    read -ra libs <<< "$LAPACK"
elif [[ "$("$CXX" -print-file-name=liblapack.so)" == liblapack.so &&
        "$("$CXX" -print-file-name=liblapack.so.3)" != liblapack.so.3 ]]; then
    libs=(-l:liblapack.so.3 -l:libblas.so.3)
else
    libs=(-llapack -lblas)
fi
flags=(-std=c++20 -O3 -march=native)
if grep -q avx512f /proc/cpuinfo 2>/dev/null; then
    flags+=(-mprefer-vector-width=512)
fi
"$CXX" -std=c++20 bounds.cpp -o bounds
./bounds
"$CXX" -std=c++20 -O1 jets.cpp -o jets
./jets
for modulus in 1 31 45; do
    "$CXX" "${flags[@]}" -DGAP="$modulus" combo.cpp -o "combo$modulus"
done
"$CXX" "${flags[@]}" join.cpp -o join
flags+=(-DHOUSE -fopenmp-simd)
"$CXX" "${flags[@]}" witness.cpp "${libs[@]}" -o witness
./witness
"$CXX" "${flags[@]}" coverage.cpp "${libs[@]}" -o coverage
"$CXX" "${flags[@]}" bridge.cpp bern.cpp "${libs[@]}" -o bridge
"$CXX" "${flags[@]}" seed.cpp bern.cpp "${libs[@]}" -o seed
"$CXX" "${flags[@]}" ncheck.cpp bern.cpp "${libs[@]}" -o ncheck
"$CXX" "${flags[@]}" -DPACE ncheck.cpp bern.cpp "${libs[@]}" -o nfast
"$CXX" "${flags[@]}" -DPACE -DCACHEONE ncheck.cpp bern.cpp "${libs[@]}" -o ncache
