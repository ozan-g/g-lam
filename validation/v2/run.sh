#!/bin/bash
# g-lam 2: accuracy of single and batch calls, and coverage of the error estimate, on every reference
# set in data/ and data/val/ (made by run_construct.sh and docs/reproducing.md). About 2 minutes on 5 cores.
#   bash validation/v2/run.sh          writes results/v2/accuracy.txt and results/v2/error_estimate.txt
set -e
cd "$(dirname "$0")/../.."
B=build/v2; mkdir -p "$B" results/v2; CXX="${CXX:-c++}"
for p in accuracy error_estimate; do "$CXX" -std=c++17 -O2 ${GLAM_ARCH--mcpu=native} -w -Iinclude validation/v2/$p.cpp -o "$B/$p" & done; wait
sets=$(for f in data/*.ref.bin data/val/*.ref.bin; do [ -f "${f%.ref.bin}.cond.bin" ] && echo "${f%.ref.bin}"; done)
echo "$sets" | xargs -P 5 -n 1 "$B/accuracy" | sort > results/v2/accuracy.txt
echo "$sets" | xargs -P 5 -n 1 "$B/error_estimate" | sort -u > results/v2/error_estimate.txt
cat results/v2/accuracy.txt
