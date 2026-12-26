#!/bin/sh
set -eu
export LC_ALL=C
cd "$(dirname "$0")"
out=$(mktemp -d "${TMPDIR:-/tmp}/pair.XXXXXXXX")
echo "Binaries in $out"
clang++ --version
for src in polar/verify ends tip middle shrink unique
do
    clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math "$src.cpp" -o "$out/${src##*/}"
done
cd "$out"
./verify
./ends
./tip
./middle 0 6000 224 110 .001 .999
./middle 6000 8000 284 58 .001 .999
./middle 8000 9000 400 32 .001 .999
./middle 9000 10000 640 20 .001 .999
./middle 0 6000 320 100 .00002 .001
./middle 6000 8600 520 40 .00002 .001
./middle 8600 9800 740 20 .00002 .001
./middle 0 6500 360 100 .999 .999998
./middle 6500 8800 540 45 .999 .999998
./middle 8800 10000 850 32 .999 .999998
./shrink 1780 17 .45 .004 .997
./unique
echo "All enclosures verified."
