#!/bin/zsh
# Build baselines + benchmark tools. Usage: ./build.sh
set -e
export GRASP="${0:A:h}"; [[ -f "$GRASP/env.sh" ]] && source "$GRASP/env.sh"  # optional project-local toolchain
G="$GRASP"; B="$G/build"; S="$G/baselines/fat/src"
mkdir -p "$B/fatmod" "$B/ivmod" "$B/ivmod_250"; cd "$B"
FFLAGS=(-O3 -mcpu=native -ffree-line-length-none)
# IVLAM=250 selects ivLam2 v2.50 (Dec 2025); default is v2.41 (2021). Binaries get suffix _250.
if [[ "$IVLAM" == "250" ]]; then
  IV="$G/baselines/ivlam250/ivLamV2p50_739981p74401/fortranInterface/ivLamRuntimeV2p50_739981p74401.f90"; IVO=ivlam250.o; SUF=_250
else
  IV="$G/baselines/ivlam2/ivLamV2p41_738416p65617/fortranInterface/ivLamRuntimeV2p41_738416p65617.f90"; IVO=ivlam2.o; SUF=""
fi
[[ -f $IVO ]] || { sed "s/'(g,100g14.5)'/'(a,100g14.5)'/g" "$IV" | tr -d '\032' > ${IVO%.o}_patched.f90; gfortran $FFLAGS -J ivmod$SUF -c ${IVO%.o}_patched.f90 -o $IVO; }
for f in kind_module.F90 numbers_module.f90 vector_module.f90 random_module.f90 gooding_module.f90 lambert_module.f90; do
  o="fat_${f%.*}.o"; [[ -f $o ]] || gfortran $FFLAGS -Jfatmod -Ifatmod -c "$S/$f" -o "$o"
done
gfortran $FFLAGS -Jfatmod -Ifatmod -c "$G/src/baselines/fwrap.f90" -o fwrap.o
FOBJ=($IVO fat_*.o fwrap.o)
# ivLam 1.06 (Russell 2019), used by bench_ivlam1 and build_same.sh (same1_*): gfortran fixes for an
# Intel-only format descriptor, the DOS end-of-file byte and the kind constants
IV1=$(ls "$G"/baselines/ivlam1/code/*/fortranInterface/ivLamRuntime*.f90 2>/dev/null | head -1)
if [[ -n "$IV1" && ! -f iv1/ivlam1.o ]]; then
  mkdir -p iv1
  sed "s/'(g,100g14.5)'/'(a,100g14.5)'/g; s/integer,parameter:: rs8=real64 , is2=int16, is4=int32/integer,parameter:: rs8=8 , is2=2, is4=4/" "$IV1" | tr -d '\032\r' > iv1/ivlam1_patched.f90
  (cd iv1 && gfortran $FFLAGS -c ivlam1_patched.f90 -o ivlam1.o && gfortran $FFLAGS -c "$G/src/baselines/fwrap_ivlam1.f90" -o fwrap_ivlam1.o)
fi
for t in "$@"; do
  clang++ -std=c++20 -O3 -mcpu=native -c "$G/src/bench/$t.cpp" -o "$t.o"
  # link with clang++: gfortran's driver breaks on paths that contain a space
  clang++ "$t.o" $FOBJ -L"$G/env/lam/lib" -lgfortran -Wl,-rpath,"$G/env/lam/lib" -o "$t$SUF"
done
