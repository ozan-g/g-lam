#!/bin/sh
# One step of the g-lam Windows campaign (windows/README.md). Runs inside w64devkit's shell; windows/kit.ps1 calls it
# once per step, with a time limit per step. It mirrors the M2 campaign scripts
# (validation/run_timing_same.sh, run_accuracy_all.sh, run_ablation.sh, tools/run_survey*.sh,
# validation/sens_validate.py grade, ctest), with every C++ part built by both GCC and Clang.
#
#   sh bench.sh <step>      steps: build unittest acc sens time_same_gcc time_same_clang
#                                   time_survey_gcc time_survey_clang abl_gcc abl_clang extra_gcc extra_clang
# Environment: GLAM_W   working folder (C:/glam_bench): w64devkit/, llvm-mingw/, baselines/, repo/
#              GLAM_QUICK=1  small sets and one repetition (quick check of the scripts)
#              GLAM_JOBS     parallel jobs for the accuracy step (default: number of cores)
set -u
STEP=$1
W=${GLAM_W:-C:/glam_bench}; R=$W/repo; B=$W/build; O=$W/out; BL=$W/baselines; LL=$W/llvm-mingw
QUICK=${GLAM_QUICK:-0}
mkdir -p "$B" "$O"
cd "$R" || exit 1
EV=$O/events.log
LIMIT=${LIMIT:-2400}   # seconds per command (the step itself is also limited by kit.ps1)
lim() {  # run a command with a time limit; a hit is logged, and the step goes on
  timeout "$LIMIT" "$@"; rc=$?
  if [ $rc -eq 124 ] || [ $rc -eq 143 ]; then echo "TIMEOUT $(date +%H:%M:%S) $STEP: $*" >> "$EV"; fi
  return 0
}
filt() { grep -v -i "ivlam rout\|reading\|loaded\|loading\|deallocated"; }
first() { for f in $1; do [ -e "$f" ] && { echo "$f"; return; }; done; }  # pattern without spaces
export CSV=1   # machine-readable output of bench_same and bench_survey (other tools ignore it)
export GLAM_IVLAM_TREE=$(first "$BL/ivlam2/*/fortranInterface/ivLamTree*.bin")
export GLAM_IVLAM1_DIR="$(first "$BL/ivlam1_coeffs/*/binLambert*")/"
if [ "$QUICK" = 1 ]; then REPS=1; SREPS=1; else REPS=7; SREPS=5; fi
T=data  # timing sets: data/time_*.bin (the exact M2 files, see docs/reproducing.md) or generated (quick)
[ "$QUICK" = 1 ] && T=$B/quick
# overrides for dry runs of the kit itself (never set by kit.ps1)
REPS=${GLAM_REPS:-$REPS}; SREPS=${GLAM_SREPS:-$SREPS}; T=${GLAM_TDIR:-$T}

ZERO="main hyperbolic nearpara longtof near180 near0 near360 nearsame"
ZERO_X="$ZERO x_ultralong x_ultrafast x_ratio x_sigma_tiny"
MREV="mrev1 mrev5 mrev20 mrev100 mrev1000 mrev10000 mrev100000 mrev_far1 mrev_far10 mrev_nearmin1 mrev_nearmin10 mrev_nearsame1 mrev_nearsame10 x_mrev_hugeM x_mrev_edge x_mrev_tight"
MTIME="mrev1 mrev5 mrev20 mrev100 mrev1000 mrev100000"
SCEN_ZERO="earth_mars earth_venus earth_jupiter jupiter_moons leo_debris geo_iod geo_reloc earth_neo earth_comet oumuamua saturn_moons cislunar gto_geo"
SCEN_MREV="jupiter_moons leo_debris geo_reloc earth_neo earth_comet saturn_moons gto_geo"

cxx() {  # cxx <gcc|clang> <args...>: the C++ compiler of each build (both use GCC's libstdc++)
  c=$1; shift
  if [ "$c" = gcc ]; then g++ -std=gnu++20 -O3 -march=native "$@"
  else "$LL/bin/clang++" --no-default-config --target=x86_64-w64-mingw32 --sysroot="$W/w64devkit" -stdlib=libstdc++ \
         -std=gnu++20 -O3 -march=native "$@"; fi
}
FLIBS=${GLAM_FLIBS:-"-lgfortran -lquadmath"}
mods_of() {  # the modules a Fortran source file defines (lower case, one per line)
  tr 'A-Z' 'a-z' < "$1" | tr -d '\r' | sed -n 's/^[[:space:]]*module[[:space:]]\{1,\}\([a-z0-9_]\{1,\}\)[[:space:]]*\(!.*\)\{0,1\}$/\1/p' | grep -v '^procedure$' || true
}
gf() {  # gfortran in the Fortran folder $FB, checked: after a compile that reports success, every
        # module the source defines must exist as a .mod file in the -J folder (on one Windows PC
        # compiles "succeeded" and left no module files). On a failure: log what is on disk, rebuild a
        # missing module from the command that made it ($FB/modsrc/<module>), wait, try again (3 times).
  src=; jd=$(pwd); prev=
  for a in "$@"; do [ "$prev" = -c ] && src=$a; [ "$prev" = -J ] && jd=$a; case $a in -J?*) jd=${a#-J};; esac; prev=$a; done
  case $jd in /*|?:*) ;; *) jd=$(pwd)/$jd;; esac
  for t in 1 2 3; do
    if gfortran "$@" 2> "$FB/gf.err"; then
      cat "$FB/gf.err" >&2; miss=
      for m in $(mods_of "$src"); do [ -s "$jd/$m.mod" ] || miss="$miss $m"; done
      if [ -z "$miss" ]; then gf_record "$@"; return 0; fi
      st="compiled without error but left no module file for:$miss"
      echo "gfortran attempt $t: $st (source $(wc -c < "$src") bytes; folder $jd holds: $(ls -a "$jd" | tr '\n' ' '))" >&2
    else
      cat "$FB/gf.err" >&2
      m=$(sed -n "s/.*Cannot open module file '\([A-Za-z0-9_]*\)\.mod'.*/\1/p" "$FB/gf.err" | head -1)
      st="error (no module named)"
      if [ -n "$m" ]; then
        st="$m.mod not found in any module folder"
        for d in "$FB/fatmod" "$FB/ivmod" "$FB/mod" "$FB/iv1" "$(pwd)"; do
          [ -e "$d/$m.mod" ] || continue
          if head -c 1 "$d/$m.mod" > /dev/null 2>&1; then st="$d/$m.mod exists and is readable"
          else st="$d/$m.mod exists but cannot be read (locked or blocked)"; fi
        done
        if [ -f "$FB/modsrc/$m" ]; then
          echo "   rebuilding module $m" >&2
          ( cd "$(head -n 1 "$FB/modsrc/$m")" && set -- && { tail -n +2 "$FB/modsrc/$m" | {
              while IFS= read -r a; do set -- "$@" "$a"; done; gfortran "$@"; }; } ) >&2 2>&1 || true
        fi
      fi
      echo "gfortran attempt $t failed: $st" >&2
    fi
    echo "RETRY $(date +%H:%M:%S) build: gfortran attempt $t ($st): $*" >> "$EV"
    sleep $((t * 2))
  done
  return 1
}
gf_record() {  # remember the command that made each module of the source file compiled by "$@"
  src=; prev=
  for a in "$@"; do [ "$prev" = -c ] && src=$a; prev=$a; done
  [ -n "$src" ] && [ -f "$src" ] || return 0
  mkdir -p "$FB/modsrc"
  for m in $(mods_of "$src"); do
    { pwd; for a in "$@"; do printf '%s\n' "$a"; done; } > "$FB/modsrc/$m"
  done
}

case $STEP in
fortran)  # (internal, called by build) the Fortran solvers, compiled in the folder $2
  set -e
  FB=$2; FF="-O3 -march=native -ffree-line-length-none"
  rm -rf "$FB"
  mkdir -p "$FB/fatmod" "$FB/ivmod" "$FB/iv1" "$FB/mod"; cd "$FB"
  IV=$(first "$BL/ivlam2/*/fortranInterface/ivLamRuntime*.f90")
  sed "s/'(g,100g14.5)'/'(a,100g14.5)'/g" "$IV" | tr -d '\032' > ivlam2_patched.f90
  gf $FF -J ivmod -c ivlam2_patched.f90 -o ivlam2.o
  FATS=$(first "$BL/fat/*/src")
  for f in kind_module.F90 numbers_module.f90 vector_module.f90 random_module.f90 gooding_module.f90 lambert_module.f90; do
    gf $FF -J"$FB/fatmod" -I"$FB/fatmod" -c "$FATS/$f" -o "fat_${f%.*}.o"
    echo "   $f ($(wc -c < "$FATS/$f") bytes) -> $(ls "$FB/fatmod" | tr '\n' ' ')"; done
  gf $FF -J"$FB/fatmod" -I"$FB/fatmod" -c "$R/src/baselines/fwrap.f90" -o fwrap.o
  IV1=$(first "$BL/ivlam1/*/fortranInterface/ivLamRuntime*.f90")
  sed "s/'(g,100g14.5)'/'(a,100g14.5)'/g; s/integer,parameter:: rs8=real64 , is2=int16, is4=int32/integer,parameter:: rs8=8 , is2=2, is4=4/" "$IV1" | tr -d '\032\r' > iv1/ivlam1_patched.f90
  (cd iv1 && gf $FF -c ivlam1_patched.f90 -o ivlam1.o && gf $FF -c "$R/src/baselines/fwrap_ivlam1.f90" -o fwrap_ivlam1.o)
  SF="$FF -fno-fast-math"
  CC_=$(first "$BL/ccs/*/fortran"); EX=$(first "$BL/excali/*/src")
  set -- "$BL"/esc/*/"Exact Solution Comparison"/fortranInterface; ES=$1   # folder name with spaces
  CCSD=; [ "$(uname)" = Darwin ] && CCSD=-DCONTOUR_APPLE_SINCOS   # Mac dry runs of the kit only
  gf $SF -cpp $CCSD -Jmod -I"$CC_" -c "$CC_/confluentcontour.f90" -o ccs.o
  gf $SF -Jmod -c "$CC_/lambert_api.f90" -o ccs_api.o
  gf $SF -cpp -DEXACT_STANDALONE -Jmod -c "$ES/exactsolution.F90" -o exact.o
  gf $SF -Jmod -I"$EX" -c "$EX/excali_solver.f90" -o excali.o
  gf $SF -Jmod -c "$EX/excali_c.f90" -o excali_c.o
  gf $SF -Jmod -c "$R/src/survey/fwrap_survey.f90" -o fwrap_survey.o
  echo "   Fortran OK in $FB"
  ;;

build)
  set -e
  echo "== compilers"; g++ --version | head -1; gfortran --version | head -1; "$LL/bin/clang++" --version | head -1
  FF="-O3 -march=native -ffree-line-length-none"
  rm -rf "$B/f" "$B/f2" "$B/gcc" "$B/clang" "$B"/*.exe   # always a clean build (no files left from an earlier run)
  echo "== Fortran solvers (gfortran, used by both builds)"
  # built by the step "fortran" below, in a fresh folder; if that fails, again in other folders
  # (on one Windows PC module files never appeared in C:\glam_bench\build\f)
  LA=$(printf '%s' "${LOCALAPPDATA:-}" | tr '\\' '/')
  FB=
  for d in "$B/f" ${LA:+"$LA/glam_f"} "$B/f2"; do
    if sh "$0" fortran "$d"; then FB=$d; break; fi
    echo "RETRY $(date +%H:%M:%S) build: the Fortran build failed in $d; building it again in another folder" >> "$EV"
    echo "   the Fortran build failed in $d; trying another folder" >&2
  done
  [ -n "$FB" ] || { echo "the Fortran build failed in every folder" >&2; exit 1; }
  [ "$FB" = "$B/f" ] || echo "   Fortran built in $FB"
  F=$FB; FOBJ="$F/ivlam2.o $F/fat_*.o $F/fwrap.o"; SOBJ="$F/ccs.o $F/ccs_api.o $F/exact.o $F/excali.o $F/excali_c.o $F/fwrap_survey.o"
  for c in gcc clang; do
    echo "== C++ ($c)"; mkdir -p "$B/$c"; cd "$B/$c"
    cxx $c -c "$R/src/bench/kernels.cpp" -o kernels.o
    cxx $c -c "$R/src/survey/survey_kernels.cpp" -o survey_kernels.o
    cxx $c -c "$R/src/bench/bench_same.cpp" -o bench_same.o
    cxx $c -DWITH_IVLAM1 -c "$R/src/bench/bench_same.cpp" -o bench_same1.o
    cxx $c -I"$R/src/survey" -c "$R/src/survey/bench_survey.cpp" -o bench_survey.o
    cxx $c -c "$R/src/bench/bench_sens.cpp" -o bench_sens.o
    cxx $c -DGLAM_STATIC -c "$R/src/bench/bench_threads.cpp" -o bench_threads.o
    cxx $c -DGLAM_STATIC -c "$R/src/bench/sens_grade.cpp" -o sens_grade.o
    cxx $c -DGLAM_STATIC -c "$R/src/glam_c.cpp" -o glam_c.o
    cxx $c -c "$R/src/bench/bench_abl.cpp" -o bench_abl.o
    for v in base tof guess geom fast none3 bracket stop domain tmin; do
      case $v in base) D_="";; tof) D_="-DGLAM_ABL_TOF";; guess) D_="-DGLAM_ABL_GUESS";; geom) D_="-DGLAM_ABL_GEOM";;
        fast) D_="-DGLAM_ABL_FAST";; none3) D_="-DGLAM_ABL_TOF -DGLAM_ABL_GUESS -DGLAM_ABL_GEOM -DGLAM_ABL_FAST";;
        bracket) D_="-DGLAM_ABL_BRACKET";; stop) D_="-DGLAM_ABL_STOP";; domain) D_="-DGLAM_ABL_DOMAIN";; tmin) D_="-DGLAM_ABL_TMIN";; esac
      cxx $c -DVAR=$v $D_ -c "$R/src/bench/abl_variant.cpp" -o v_$v.o
    done
    # linking: GCC's driver for both builds (one C++ runtime, libstdc++, and GCC's Fortran runtime)
    g++ bench_same.o kernels.o $FOBJ $FLIBS -o "$B/same_$c.exe"
    g++ bench_same1.o kernels.o "$F/iv1/ivlam1.o" "$F/iv1/fwrap_ivlam1.o" $FLIBS -o "$B/same1_$c.exe"
    g++ bench_survey.o survey_kernels.o kernels.o $FOBJ $SOBJ $FLIBS -o "$B/survey_$c.exe"
    g++ bench_sens.o $FOBJ $FLIBS -o "$B/sens_$c.exe"
    g++ bench_threads.o glam_c.o -o "$B/threads_$c.exe"
    g++ sens_grade.o glam_c.o -o "$B/sens_grade_$c.exe"
    g++ bench_abl.o v_*.o -o "$B/abl_$c.exe"
  done
  cd "$B"
  g++ -std=gnu++20 -O3 -march=native "$R/src/bench/sens_dump_ivlam.cpp" $FOBJ $FLIBS -o sens_dump_ivlam.exe
  g++ -std=gnu++20 -O3 "$R/src/bench/gencases.cpp" -o gencases.exe
  g++ -std=gnu++20 -O3 "$R/src/bench/gencases_mrev.cpp" -o gencases_mrev.exe
  if [ "$QUICK" = 1 ]; then
    mkdir -p quick
    for s in $ZERO; do ./gencases.exe $s 20000 7 quick/time_$s.bin; done
    for M in 1 5 20 100 1000 100000; do ./gencases_mrev.exe $M 5000 7 quick/time_mrev$M.bin; done
  fi
  ls -1 "$B"/*.exe | wc -l | sed 's/^/executables built: /'
  echo "BUILD OK"
  ;;

unittest)  # the repository's own C++ and C test suites, with each compiler (ctest)
  PATH="$PATH:$LL/bin"   # the Clang build uses llvm-mingw's own runtime DLLs (libc++, libunwind)
  for c in gcc clang; do
    echo "== unit tests ($c)"
    rm -rf "$B/ut_$c"
    if [ $c = gcc ]; then CC=gcc CXX=g++; else CC="$LL/bin/clang"; CXX="$LL/bin/clang++"; fi
    CC=$CC CXX=$CXX cmake -S "$R" -B "$B/ut_$c" -G Ninja -DCMAKE_BUILD_TYPE=Release -DGLAM_BUILD_EXAMPLES=OFF > "$O/unittest_${c}_configure.log" 2>&1 \
      && cmake --build "$B/ut_$c" > "$O/unittest_${c}_build.log" 2>&1 \
      && (cd "$B/ut_$c" && ctest --output-on-failure 2>&1) | tee "$O/unittest_$c.txt" | tail -4 \
      || echo "UNIT TESTS ($c): configure/build failed, see unittest_${c}_*.log"
  done
  ;;

acc)  # accuracy and failures of every solver on every set (both builds), in parallel jobs
  J=$B/accjobs; rm -rf "$J"; mkdir -p "$J"; n=0
  job() { n=$((n + 1)); printf '%s\n' "$*" > "$J/$(printf %05d $n).sh"; }
  for c in gcc clang; do
    run() {  # run <mode> <cases> <ref>: bench_same (every classic solver) and, for zero-rev, ivLam1
      cnd=${2%.bin}.cond.bin; [ -f "$cnd" ] || cnd=
      job "lim $B/same_$c.exe $1 $2 $3 $cnd 2>/dev/null | filt > \$OUT.all_$c"
      [ $1 = acc ] && job "lim $B/same1_$c.exe acc $2 $3 $cnd 2>/dev/null | grep ivlam1 | grep -v -i loading > \$OUT.all_$c"
      # the survey harness (EXCALI and the other recent solvers), as tools/run_survey*.sh. Gooding's
      # cost grows with M (up to 1e8 in tof_mrev): skipped there, as on the M2
      sk="unset SKIP"; case $2 in *tof_mrev*) sk="export SKIP=gooding";; esac
      job "$sk; lim $B/survey_$c.exe $1 $2 $3 $cnd 2>/dev/null | grep -E '^(gcc|clang)' > \$OUT.survey_$c; unset SKIP"
    }
    for s in $ZERO_X; do run acc data/acc_$s.bin data/acc_$s.ref.bin; done
    for s in $MREV; do run macc data/acc_$s.bin data/acc_$s.ref.bin; done
    for f in data/scenarios/*_zero_acc.bin; do run acc $f ${f%.bin}.ref.bin; done
    for f in data/scenarios/*_mrev_acc.bin; do run macc $f ${f%.bin}.ref.bin; done
    if [ "$QUICK" != 1 ] && [ -f data/val/zero.bin ]; then
      for s in zero hyperbolic tof_zero near_singular_zero; do run acc data/val/$s.bin data/val/$s.ref.bin; done
      for s in mrev tof_mrev near_singular_mrev; do run macc data/val/$s.bin data/val/$s.ref.bin; done
    fi
  done
  NJ=${GLAM_JOBS:-$(nproc)}; [ "$QUICK" = 1 ] && NJ=2
  echo "== $n accuracy jobs on $NJ parallel workers"
  worker() {  # worker <w>: jobs w, w+NJ, w+2NJ, ...
    i=0; for f in "$J"/*.sh; do
      if [ $((i % NJ)) -eq "$1" ]; then OUT=${f%.sh}; . "$f"; echo "done $(basename $f)" >> "$J/progress"; fi
      i=$((i + 1)); done
  }
  w=0; while [ $w -lt "$NJ" ]; do worker $w & w=$((w + 1)); done; wait
  for c in gcc clang; do
    { echo "compiler,set,solver,median,p99,p999,max,fails,n,exist_mismatch,fails_beyond_10kappa"; cat "$J"/*.all_$c 2>/dev/null; } > "$O/accuracy_all_$c.csv"
    cat "$J"/*.survey_$c 2>/dev/null > "$O/survey_acc_$c.csv"
    echo "accuracy_all_$c.csv: $(($(wc -l < "$O/accuracy_all_$c.csv") - 1)) rows; survey_acc_$c.csv: $(wc -l < "$O/survey_acc_$c.csv") rows"
  done
  ;;

sens)  # derivatives against the 60-digit finite-difference references (claim 5)
  if [ ! -f data/val/sens_zero.bin ]; then echo "no derivative references (data/val absent): skipped"; exit 0; fi
  for c in gcc clang; do
    echo "== sensitivities ($c)"
    for f in zero mrev near_singular hyperbolic tof; do
      [ $c = gcc ] && { "$B/sens_grade_gcc.exe" lines data/val/sens_$f.bin > "$B/sens_$f.lines"
                         lim "$B/sens_dump_ivlam.exe" < "$B/sens_$f.lines" > "$B/sens_$f.ivlam" 2>/dev/null; }
      lim "$B/sens_grade_$c.exe" grade data/val/sens_$f.bin "$B/sens_$f.ivlam"
    done
  done | tee "$O/sensitivities.txt"
  ;;

time_same_*)  # the same-harness timing of every solver (validation/run_timing_same.sh), one build
  c=${STEP#time_same_}; out=$O/timing_same_$c.csv
  [ -f "$out" ] || echo "compiler,set,solver,min_ns,median_ns,q25_ns,q75_ns" > "$out"
  for s in $ZERO; do
    echo "zero $s $(date +%T)"
    lim "$B/same_$c.exe" time $T/time_$s.bin $REPS 2>/dev/null | filt >> "$out"
    lim "$B/same1_$c.exe" time $T/time_$s.bin $REPS 2>/dev/null | grep ivlam1 | grep -v -i loading >> "$out"
  done
  for s in $MTIME; do echo "mrev $s $(date +%T)"; lim "$B/same_$c.exe" mtime $T/time_$s.bin $REPS 2>/dev/null | filt >> "$out"; done
  if [ "$QUICK" != 1 ] && [ -d data/scenarios/timing ]; then
    D=data/scenarios/timing
    for s in $SCEN_ZERO; do for v in zero zero_shuf; do
      echo "scenario $s $v $(date +%T)"
      lim "$B/same_$c.exe" time $D/${s}_$v.bin $SREPS 2>/dev/null | filt >> "$out"
      lim "$B/same1_$c.exe" time $D/${s}_$v.bin $SREPS 2>/dev/null | grep ivlam1 | grep -v -i loading >> "$out"
    done; done
    for s in $SCEN_MREV; do for v in mrev mrev_shuf; do
      [ -f $D/${s}_$v.bin ] || continue
      echo "scenario $s $v $(date +%T)"; lim "$B/same_$c.exe" mtime $D/${s}_$v.bin $SREPS 2>/dev/null | filt >> "$out"
    done; done
  fi
  echo "DONE $(date)" >> "$out"
  ;;

time_survey_*)  # timing of the survey solvers (tools/run_survey.sh), one build
  c=${STEP#time_survey_}; out=$O/survey_time_$c.csv; : > "$out"
  for s in $ZERO; do echo "time $s $(date +%T)"; lim "$B/survey_$c.exe" time $T/time_$s.bin $REPS 2>/dev/null | grep -E '^(gcc|clang)' >> "$out"; done
  for s in $MTIME; do echo "mtime $s $(date +%T)"; lim "$B/survey_$c.exe" mtime $T/time_$s.bin $REPS 2>/dev/null | grep -E '^(gcc|clang)' >> "$out"; done
  ;;

abl_*)  # ablation: what each part of g-lam contributes (validation/run_ablation.sh), one build
  c=${STEP#abl_}; out=$O/ablation_$c.csv; A=$B/abl_$c.exe; AR=9; [ "$QUICK" = 1 ] && AR=1
  echo "set,variant,kind,a,b,c,d,e,f,g" > "$out"
  for s in $ZERO; do lim "$A" acc data/acc_$s.bin data/acc_$s.ref.bin >> "$out"; done
  for s in mrev1 mrev5 mrev100 mrev10000 mrev_nearmin1 mrev_far1 mrev_nearsame1; do lim "$A" macc data/acc_$s.bin data/acc_$s.ref.bin >> "$out"; done
  for s in $ZERO; do echo "time $s $(date +%T)"; lim "$A" time $T/time_$s.bin $AR >> "$out"; done
  for s in mrev1 mrev5 mrev100 mrev100000; do echo "mtime $s $(date +%T)"; lim "$A" mtime $T/time_$s.bin $AR >> "$out"; done
  for M in 10 100 1000; do lim "$A" all data/acc_main.bin $M 5 | sed "s|^data/acc_main.bin|solve_all_M$M|" >> "$out"; done
  ;;

extra_*)  # derivative timing (g-lam vs ivLam2) and multi-thread throughput, one build
  c=${STEP#extra_}
  { echo "== sensitivities (bench_sens, main set: g-lam vs ivLam2), $c"
    lim "$B/sens_$c.exe" $T/time_main.bin $REPS 2>/dev/null | filt
    echo "== multi-thread throughput (bench_threads, main set, up to 8 threads as on the M2), $c"
    lim "$B/threads_$c.exe" $T/time_main.bin 8 2>/dev/null | filt
    echo "== multi-thread throughput, all hardware threads, $c"
    lim "$B/threads_$c.exe" $T/time_main.bin 2>/dev/null | filt; } | tee "$O/timing_extra_$c.txt"
  ;;
*) echo "unknown step $STEP"; exit 2 ;;
esac
