#!/bin/bash
# What each part of g-lam buys: the C library built without one part at a time (docs/ablation.md).
#   bash validation/ablation/run.sh build|acc|time      about 1 minute each; `time` needs a quiet machine
# Writes results/v21/ablation_accuracy.csv and ablation_time.csv; tools/doc_tables.py puts them into the document.
set -e
cd "$(dirname "$0")/../.."; G="$PWD"; O="$G/build/ablation"; mkdir -p "$O"; CXX="${CXX:-c++}"
K="-DGLAM_ABL_KERNEL"
VARIANTS="full|
notables|-DOFF
nolanes|-DOFF -DGLAM_ABL_LANES
noguess|-DOFF -DGLAM_ABL_GUESS
nocross|-DOFF -DGLAM_ABL_CROSS
nonearmin|-DOFF -DGLAM_ABL_NEARMIN
nokernel|-DOFF $K
s_tof|-DOFF $K -DGLAM_ABL_TOF
s_guess|-DOFF $K -DGLAM_ABL_GUESS
s_geom|-DOFF $K -DGLAM_ABL_GEOM
s_fast|-DOFF $K -DGLAM_ABL_FAST
s_bracket|-DOFF $K -DGLAM_ABL_BRACKET
s_stop|-DOFF $K -DGLAM_ABL_STOP
s_tmin|-DOFF $K -DGLAM_ABL_TMIN"
ALL=$(echo "$VARIANTS" | cut -d'|' -f1 | paste -sd, -)
one() {  # name|flags
  n=${1%%|*}; f=${1#*|}; d=ON; [[ $f == *-DOFF* ]] && d=OFF; f=${f/-DOFF/}
  cmake -S "$G" -B "$O/$n" -DCMAKE_BUILD_TYPE=Release -DGLAM_BUILD_EXAMPLES=OFF -DGLAM_BUILD_TESTS=OFF -DGLAM_DIRECT=$d -DCMAKE_CXX_FLAGS="$f" > "$O/$n.log" 2>&1
  cmake --build "$O/$n" >> "$O/$n.log" 2>&1 || { tail -20 "$O/$n.log"; exit 1; }
  for e in dylib so; do [ -f "$O/$n/libglam.$e" ] && cp "$O/$n/libglam.$e" "$O/$n.$e"; done; echo "$n"
}
case $1 in
  build) export -f one; export G O; echo "$VARIANTS" | tr '\n' '\0' | xargs -0 -P 4 -I{} bash -c 'one "$1"' _ {}
         "$CXX" -std=c++17 -O2 validation/ablation/bench.cpp -o "$O/bench" -ldl ;;
  acc)   S=""; for f in data/acc_*.ref.bin data/val/near_singular_*.ref.bin; do [ -f "${f%.ref.bin}.cond.bin" ] && S="$S ${f%.ref.bin}"; done
         "$O/bench" acc 0 "$O" "$ALL" $S > results/v21/ablation_accuracy.csv ;;
  time)  T=""; for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame mrev1 mrev100 mrev100000; do T="$T data/time_$s.bin"; done
         "$O/bench" time 5 "$O" "$ALL" $T > results/v21/ablation_time.csv
         "$O/bench" all 3 "$O" full,notables,nokernel,s_tmin data/acc_main.bin >> results/v21/ablation_time.csv ;;
  all)   grep -v ',all' results/v21/ablation_time.csv > "$O/t.csv"   # only the solve_all rows again
         "$O/bench" all 3 "$O" full,notables,nokernel,s_tmin data/acc_main.bin >> "$O/t.csv"; mv "$O/t.csv" results/v21/ablation_time.csv ;;
  *) sed -n 2,4p "$0"; exit 2 ;;
esac
