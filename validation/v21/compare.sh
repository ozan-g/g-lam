#!/bin/zsh
# g-lam 2.1 (its C library) against every other solver, in one program and one run, on a quiet machine.
#   zsh validation/v21/compare.sh build|acc|time|porkchop|scenarios|scenarios_ivlam1|kappa      (time: an hour)
# Needs ./build.sh, ./build_same.sh and ./build_survey.sh to have run (the other solvers' objects) and
# EXCALI 5eea3af in baselines/survey/EXCALI-5eea3af (validation/fetch_baselines.sh).
# Where the linker places code and tables moves some solvers' times by up to 28%, so there are three programs:
#   a  -O3 -mcpu=native for everything
#   b  objects linked in the opposite order; EXCALI, ConfluentContour and Fastlambert with exactly their authors' flags
#   c  a third order
# Every solver, g-lam included, is then given its best median of the three (tools/report_v21.py, tools/make_figures.py).
set -e
G="${0:A:h:h:h}"; [[ -f "$G/env.sh" ]] && source "$G/env.sh"; cd "$G"
O="$G/build/compare"; S="$G/baselines/survey"; X="$S/EXCALI-5eea3af"; R="$G/results/v21"; mkdir -p "$O/mod" "$O/modb" "$R"
E="$G/env/lam"; GCCLIB="$E/lib/gcc/arm64-apple-darwin20.0.0/16.2.0"
if [[ $1 == build ]]; then
  cmake -S . -B build/v21 -DCMAKE_BUILD_TYPE=Release -DGLAM_BUILD_EXAMPLES=OFF >/dev/null; cmake --build build/v21 --parallel >/dev/null
  cd "$O"; F=(-O3 -ffree-line-length-none -fno-fast-math); XF=(-fno-trapping-math -finline-limit=2000)
  gfortran $F $XF -mcpu=native -Jmod -I"$X/src" -c "$X/src/excali_solver.f90" -o excali.o
  gfortran $F $XF -mcpu=native -Jmod -c "$X/src/excali_c.f90" -o excali_c.o
  gfortran $F $XF -Jmodb -I"$X/src" -c "$X/src/excali_solver.f90" -o excali_b.o
  gfortran $F $XF -Jmodb -c "$X/src/excali_c.f90" -o excali_c_b.o
  C="$S/ConfluentContour/fortran"
  gfortran $F -cpp -DCONTOUR_APPLE_SINCOS -Jmodb -I"$C" -c "$C/confluentcontour.f90" -o ccs_b.o
  gfortran $F -Jmodb -c "$C/lambert_api.f90" -o ccs_api_b.o
  CX=(clang++ -std=c++20 -O3)
  $CX -I"$G/baselines/fastlambert/include" -c "$G/src/survey/fastlambert_kernel.cpp" -o fl_b.o
  $CX -mcpu=native -DWITH_FASTLAMBERT -DWITH_ALL -I"$G/src/survey" -c "$G/src/survey/bench_survey.cpp" -o main.o
  $CX -mcpu=native -I"$G/include" -c "$G/src/bench/kernels_v21.cpp" -o k21.o
  $CX -mcpu=native -c "$G/src/bench/kernels.cpp" -o kernels.o
  V=(../survey/survey_kernels.o ../survey/exact.o ../survey/fwrap_survey.o)
  A=(main.o k21.o kernels.o ../ivlam2.o ../fat_*.o ../fwrap.o excali.o excali_c.o ../survey/{ccs,ccs_api,fastlambert_kernel}.o $V)
  BB=($V fl_b.o ccs_api_b.o ccs_b.o excali_c_b.o excali_b.o ../fwrap.o ../fat_*.o ../ivlam2.o kernels.o k21.o main.o)
  CC=(main.o excali.o excali_c.o ../survey/{fastlambert_kernel,ccs,ccs_api}.o k21.o $V ../fwrap.o ../fat_*.o kernels.o ../ivlam2.o)
  L=(-L"$G/build/v21" -lglam -Wl,-rpath,"$G/build/v21" -L"$E/lib" -L"$GCCLIB" -lgfortran -lgcc -Wl,-rpath,"$E/lib")
  clang++ $A $L -o cmp_a; clang++ $BB $L -o cmp_b; clang++ $CC $L -o cmp_c
  # ivLam1 shares module names with ivLam2, so it has its own program, in two link orders
  clang++ ../bench_same1.o ../kernels_clang.o ../iv1/ivlam1.o ../iv1/fwrap_ivlam1.o $L -o cmp1_a
  clang++ ../iv1/fwrap_ivlam1.o ../iv1/ivlam1.o ../kernels_clang.o ../bench_same1.o $L -o cmp1_b
  echo built; exit
fi
export CSV=1
ZERO=(main hyperbolic nearpara longtof near180 near0 near360 nearsame); MREV=(mrev1 mrev5 mrev20 mrev100 mrev1000 mrev100000)
if [[ $1 == acc ]]; then  # the others' code has not changed since results/v2, whose rows stand
  export SKIP=g-lam_headers,g-lam_two_calls,izzo,gooding,ivlam2,ccs,ccs_api,exact_v22,fex_oldenhuis,lh_thorne,lh_der,fastlambert,mcelreath,vallado,battin,avanzini,gauss,arora_fat
  for f in data/acc_*.cond.bin data/val/*.cond.bin data/scenarios/*_acc.cond.bin; do
    b=${f%.cond.bin}; m=acc; [[ $b == *mrev* ]] && m=macc
    timeout 600 "$O/cmp_a" $m $b.bin $b.ref.bin $b.cond.bin 2>/dev/null | grep ^clang
  done > "$R/compare_accuracy.csv"
elif [[ $1 == time ]]; then
  for v in a b c; do : > "$R/compare_time_$v.csv"; done; : > "$R/compare_time_ivlam1.csv"
  for s in $ZERO $MREV; do
    m=time; [[ $s == mrev* ]] && m=mtime
    for v in a b c; do
      # solvers more than ten times slower than g-lam cannot change a comparison: timed once, in a
      [[ $v == a ]] && unset SKIP || export SKIP=gauss,lh_der,lh_thorne,battin,avanzini,mcelreath,exact_v22,fex_oldenhuis
      [[ $s == mrev1000* && $v != a ]] && SKIP+=,gooding
      timeout 1200 "$O/cmp_$v" $m data/time_$s.bin 9 2>/dev/null | grep ^clang >> "$R/compare_time_$v.csv"
    done
    [[ $m == time ]] && for v in a b; do timeout 600 "$O/cmp1_$v" time data/time_$s.bin 5 2>/dev/null | grep ^clang | grep ivlam1 >> "$R/compare_time_ivlam1.csv"; done
    echo "$(date +%T) $s load $(sysctl -n vm.loadavg)"
  done
elif [[ $1 == porkchop ]]; then  # Earth-Mars grid in its natural order and shuffled (sets made by validation/run_timing_same.sh)
  : > "$R/compare_time_porkchop.csv"; export SKIP=gauss,lh_der,lh_thorne,battin,avanzini,mcelreath,exact_v22,fex_oldenhuis,vallado
  for s in earth_mars_zero earth_mars_zero_shuf; do
    for v in a b c; do timeout 60 "$O/cmp_$v" time data/scenarios/timing/$s.bin 9 2>/dev/null | grep ^clang; done
    for v in a b; do timeout 60 "$O/cmp1_$v" time data/scenarios/timing/$s.bin 5 2>/dev/null | grep ^clang | grep ivlam1; done
  done >> "$R/compare_time_porkchop.csv"
elif [[ $1 == scenarios || $1 == scenarios_ivlam1 ]]; then  # the 40 mission slices; each waits (at most 1 min) until the rest of the machine is quiet
  # ivLam1 apart: it reads its 68 MB of tables again in every run (GLAM_IVLAM1_DIR: a copy on a fast disk helps)
  export SKIP=gauss,lh_der,lh_thorne,battin,avanzini,mcelreath,exact_v22,fex_oldenhuis,vallado,ccs_api
  quiet() { for i in {1..12}; do u=$(top -l 2 -n 0 -s 1 | awk '/CPU usage/{x=$7} END{print int(100-x)}'); (( u < 25 )) && return; sleep 3; done; echo "not quiet: $1" >&2; }
  if [[ $1 == scenarios ]]; then P=cmp; V=(a b c); L=(data/scenarios/timing/*.bin); else P=cmp1; V=(a b); L=(data/scenarios/timing/*zero*.bin); fi
  for f in $L; do
    m=time; [[ $f == *mrev* ]] && m=mtime
    quiet $f
    for v in $V; do timeout 90 "$O/${P}_$v" $m $f 7 2>/dev/null | grep ^clang | { [[ $P == cmp ]] && cat || grep ivlam1; }; done
  done > "$R/compare_time_$1.csv"
elif [[ $1 == kappa ]]; then
  GLAM_LIBRARY="$G/build/v21/libglam.dylib" PYTHONPATH="$G/python" python validation/kappa_ratio.py > "$R/kappa_ratio.txt"; cat "$R/kappa_ratio.txt"
fi
