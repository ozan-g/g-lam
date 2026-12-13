#!/bin/zsh
# Same-compiler builds of the benchmark (see src/bench/bench_same.cpp):
#   build/same_clang   C++ solver kernels by Apple clang   (Fortran solvers by gfortran 16.2)
#   build/same_gcc     C++ solver kernels by GCC g++ 16.2  (Fortran solvers by gfortran 16.2)
#                      -> every solver compiled by GCC 16.2, identical flags -O3 -mcpu=native
#   build/same1_clang, build/same1_gcc   the same with ivLam 1.06 in place of ivLam2 + toolkit
# The harness is compiled by clang in all four. Requires ./build.sh to have built the Fortran objects.
set -e
export GRASP="${0:A:h}"; [[ -f "$GRASP/env.sh" ]] && source "$GRASP/env.sh"  # optional project-local toolchain
# GCC drivers break on a space in the path: GLAM_NOSPACE_ROOT may point to a space-free alias (symlink) of the repository
W="${GLAM_NOSPACE_ROOT:-$GRASP}"; B="$W/build"; E="${GLAM_TOOLCHAIN:-$W/env/lam}"
FLAGS=(-O3 -mcpu=native)
cd "$B"
clang++ -std=c++20 $FLAGS -c "$W/src/bench/kernels.cpp" -o kernels_clang.o
# GCC: patched spec file (the conda prefix contains a space), assembler helper on PATH
( export PATH="$E/bin:$PATH" GCC_EXEC_PREFIX="$E/lib/gcc/"
  "$E/bin/g++" -dumpspecs | sed "s|$GRASP|$W|g" > nospace.specs
  "$E/bin/g++" -specs=nospace.specs -std=c++20 $FLAGS -c "$W/src/bench/kernels.cpp" -o kernels_gcc.o )
GCCLIB="$E/lib/gcc/arm64-apple-darwin20.0.0/16.2.0"
clang++ -std=c++20 $FLAGS -c "$W/src/bench/bench_same.cpp" -o bench_same.o
clang++ -std=c++20 $FLAGS -DWITH_IVLAM1 -c "$W/src/bench/bench_same.cpp" -o bench_same1.o
for c in clang gcc; do
  clang++ bench_same.o kernels_$c.o ivlam2.o fat_*.o fwrap.o -L"$E/lib" -L"$GCCLIB" -lgfortran -lgcc -Wl,-rpath,"$E/lib" -o same_$c
  clang++ bench_same1.o kernels_$c.o iv1/ivlam1.o iv1/fwrap_ivlam1.o -L"$E/lib" -L"$GCCLIB" -lgfortran -lgcc -Wl,-rpath,"$E/lib" -o same1_$c
done
echo "built same_clang same_gcc same1_clang same1_gcc"
