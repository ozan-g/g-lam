#!/bin/zsh
# Solver survey (2026-11-27): builds the third-party Fortran solvers fetched into baselines/survey/
# and the survey harness src/survey/bench_survey.cpp. Benchmark only; nothing here is redistributed.
set -e
G="${0:A:h}"; [[ -f "$G/env.sh" ]] && source "$G/env.sh"  # optional project-local toolchain
O="$G/build/survey"; S="$G/baselines/survey"; mkdir -p "$O/mod"
F=(-O3 -mcpu=native -ffree-line-length-none -fno-fast-math)
cd "$O"
[[ -z $SKIPF ]] && gfortran $F -cpp -DCONTOUR_APPLE_SINCOS -Jmod -I"$S/ConfluentContour/fortran" -c "$S/ConfluentContour/fortran/confluentcontour.f90" -o ccs.o
[[ -z $SKIPF ]] && gfortran $F -Jmod -c "$S/ConfluentContour/fortran/lambert_api.f90" -o ccs_api.o
[[ -z $SKIPF ]] && gfortran $F -cpp -DEXACT_STANDALONE -Jmod -c "$S/Exact-Solution-Comparison/Exact Solution Comparison/fortranInterface/exactsolution.F90" -o exact.o
[[ -z $SKIPF ]] && gfortran $F -Jmod -I"$S/EXCALI/src" -c "$S/EXCALI/src/excali_solver.f90" -o excali.o
[[ -z $SKIPF ]] && gfortran $F -Jmod -c "$S/EXCALI/src/excali_c.f90" -o excali_c.o
[[ -z $SKIPF ]] && gfortran $F -Jmod -c "$G/src/survey/fwrap_survey.f90" -o fwrap_survey.o
echo "fortran objects built"
cd "$G/build"
E="$G/env/lam"; GCCLIB="$E/lib/gcc/arm64-apple-darwin20.0.0/16.2.0"
# Fastlambert (added December 2026), if fetched into baselines/fastlambert
FL=(); FLO=()
if [[ -d "$G/baselines/fastlambert/include" ]]; then
  clang++ -std=c++20 -O3 -mcpu=native -I"$G/baselines/fastlambert/include" -c "$G/src/survey/fastlambert_kernel.cpp" -o survey/fastlambert_kernel.o
  FL=(-DWITH_FASTLAMBERT); FLO=(survey/fastlambert_kernel.o)
fi
clang++ -std=c++20 -O3 -mcpu=native $FL -I"$G/src/survey" -c "$G/src/survey/bench_survey.cpp" -o survey/bench_survey.o
clang++ -std=c++20 -O3 -mcpu=native -c "$G/src/survey/survey_kernels.cpp" -o survey/survey_kernels.o
# the g-lam / Izzo / Gooding kernels, recompiled every time so that the current g-lam headers are measured
clang++ -std=c++20 -O3 -mcpu=native -c "$G/src/bench/kernels.cpp" -o survey/kernels_clang.o
clang++ survey/bench_survey.o $FLO survey/survey_kernels.o survey/kernels_clang.o ivlam2.o fat_*.o fwrap.o survey/{ccs,ccs_api,exact,excali,excali_c,fwrap_survey}.o \
  -L"$E/lib" -L"$GCCLIB" -lgfortran -lgcc -Wl,-rpath,"$E/lib" -o survey/bench_survey
echo "built build/survey/bench_survey"
