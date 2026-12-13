#!/bin/zsh
# Build the ablation harness (all g-lam variants linked into one binary): build/bench_abl
set -e
G="${GRASP:-${0:A:h}}"; B="$G/build/abl"; mkdir -p "$B"; cd "$B"
F=(-std=c++20 -O3 -mcpu=native)
typeset -A V
V=(base "" tof "-DGLAM_ABL_TOF" guess "-DGLAM_ABL_GUESS" geom "-DGLAM_ABL_GEOM" fast "-DGLAM_ABL_FAST"
   none3 "-DGLAM_ABL_TOF -DGLAM_ABL_GUESS -DGLAM_ABL_GEOM -DGLAM_ABL_FAST"
   bracket "-DGLAM_ABL_BRACKET" stop "-DGLAM_ABL_STOP" domain "-DGLAM_ABL_DOMAIN" tmin "-DGLAM_ABL_TMIN")
for v in ${(k)V}; do clang++ $F -DVAR=$v ${=V[$v]} -c "$G/src/bench/abl_variant.cpp" -o v_$v.o; done
clang++ $F -c "$G/src/bench/bench_abl.cpp" -o bench_abl.o
clang++ bench_abl.o v_*.o -o "$G/build/bench_abl"
echo built build/bench_abl
