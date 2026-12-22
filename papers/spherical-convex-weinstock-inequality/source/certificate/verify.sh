#!/bin/sh
# Run in this directory. The destination must be a new directory.
set -eu
out=${1:?please supply an unused output directory}
mkdir "$out"
compiler=${CXX:-clang++}
for n in 3 4 5 6; do
    python3 -B "s$n.py" > "$out/s$n.txt"
    tail -1 "$out/s$n.txt"
done
for prog in deform near; do
    "$compiler" -std=c++17 -O3 -fno-fast-math -ffp-contract=off "$prog.cpp" -o "$out/$prog"
done
"$out/deform" 6 199 4096 64 16 5 > "$out/deform.txt"
"$out/near" 6 39 4096 1 > "$out/near.txt"
python3 -B certify.py "$out/deform.txt" "$out/near.txt"
