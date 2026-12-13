#!/bin/zsh
# Same-compiler build: every solver -- g-lam and the C++ ports (g++) and the Fortran codes ivLam2,
# Fortran Astrodynamics Toolkit (gfortran) -- compiled by GCC 16.2 with identical flags, and linked
# by g++. Binaries go to build_gcc/. Usage: ./build_gcc.sh bench bench_mrev
set -e
export GRASP="${0:A:h}"; [[ -f "$GRASP/env.sh" ]] && source "$GRASP/env.sh"  # optional project-local toolchain
# GCC drivers break on a space in the path: GLAM_NOSPACE_ROOT may point to a space-free alias (symlink) of the repository
W="${GLAM_NOSPACE_ROOT:-$GRASP}"
B="$W/build_gcc"; S="$W/baselines/fat/src"; E="${GLAM_TOOLCHAIN:-$W/env/lam}"
FLAGS=(-O3 -mcpu=native)
mkdir -p "$B/fatmod" "$B/ivmod"; cd "$B"
# conda's GCC spec file hard-codes the prefix (which contains the space): use a patched copy, run the
# drivers from the space-free path, and let the assembler find its helper on PATH. conda-forge's g++
# for macOS uses the system libc++ (and the system libm, like the clang build), so only the compiler
# itself differs between build/ and build_gcc/.
export PATH="$E/bin:$PATH" GCC_EXEC_PREFIX="$E/lib/gcc/"
"$E/bin/g++" -dumpspecs | sed "s|$GRASP|$W|g" > nospace.specs
GXX=("$E/bin/g++" -specs=nospace.specs); GF=("$E/bin/gfortran" -specs=nospace.specs)
SDKLIB=/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/lib
IV="$W/baselines/ivlam2/ivLamV2p41_738416p65617/fortranInterface/ivLamRuntimeV2p41_738416p65617.f90"
[[ -f ivlam2.o ]] || { sed "s/'(g,100g14.5)'/'(a,100g14.5)'/g" "$IV" | tr -d '\032' > ivlam2_patched.f90; "${GF[@]}" $FLAGS -ffree-line-length-none -J ivmod -c ivlam2_patched.f90 -o ivlam2.o; }
for f in kind_module.F90 numbers_module.f90 vector_module.f90 random_module.f90 gooding_module.f90 lambert_module.f90; do
  o="fat_${f%.*}.o"; [[ -f $o ]] || "${GF[@]}" $FLAGS -ffree-line-length-none -Jfatmod -Ifatmod -c "$S/$f" -o "$o"
done
"${GF[@]}" $FLAGS -ffree-line-length-none -Jfatmod -Ifatmod -c "$W/src/baselines/fwrap.f90" -o fwrap.o
for t in "$@"; do
  "${GXX[@]}" -std=c++20 $FLAGS -c "$W/src/bench/$t.cpp" -o "$t.o"
  "${GXX[@]}" "$t.o" ivlam2.o fat_*.o fwrap.o -L"$E/lib" -L"$SDKLIB" -lgfortran -Wl,-rpath,"$E/lib" -o "$t"
done
echo "built with: $("${GXX[@]}" --version | head -1)"
