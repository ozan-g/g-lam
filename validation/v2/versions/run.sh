#!/bin/bash
# Speed of two versions of g-lam in one process, single calls and batches, with GCC and Clang. About 2 minutes.
#   git clone --depth 1 -b v1.0.0 https://github.com/ozan-g/g-lam old && bash validation/v2/versions/run.sh old/include
# ARCH_FLAGS: default -mcpu=native on ARM, -mavx2 -mfma on x86-64. Without the argument only this version is timed.
set -e
cd "$(dirname "$0")"; NEW="$(cd ../../../include && pwd)"; OLD=${1:+$(cd - >/dev/null; cd "$1" && pwd)}
case $(uname -m) in arm64|aarch64) F=${ARCH_FLAGS--mcpu=native};; *) F=${ARCH_FLAGS--mavx2 -mfma};; esac
T=$(mktemp -d); L=""; O=()
build() { n=$1; inc=$2; shift 2; L="$L X($n)"; O+=("$T/$n.o")
  "$@" -std=c++20 -O3 $F -w -ffp-contract=off "-I$inc" -Dglam=glam_$n -Dglam_table=gt_$n -Dglam_xm=gx_$n -Dglam_branch=gb_$n -DNAME=$n '-DVER=<glam/lambert.hpp>' -c solver.cpp -o "$T/$n.o"; }
for c in g++ clang++; do command -v $c >/dev/null || continue
  p=${c%++}; p=${p/clang/c}; [ -n "$OLD" ] && build ${p}1 "$OLD" $c; build ${p}2 "$NEW" $c; done
sed "s/^LIST/$L/" compare.cpp > "$T/main.cpp"; c++ -O2 -std=c++20 -w "$T/main.cpp" "${O[@]}" -o "$T/main"
echo "ns per problem; g: GCC, c: Clang; 1: the other version, 2: this one"; "$T/main"
