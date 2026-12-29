#!/bin/zsh
# Timing campaign for g-lam 2.0 -> results/v2/: survey_time.csv (survey harness, with EXCALI and Fastlambert),
# timing_same_m2.csv and timing_extra_m2.txt (validation/run_timing_same.sh: clang and all-GCC, natural and shuffled
# scenario grids, derivatives, threads). About 2 h on a quiet Apple M2; every step is time-limited.
# Needs build_same.sh and build_survey.sh run first. Nothing else should run meanwhile.
G="${0:A:h:h:h}"; cd "$G"; R=results/v2; E="$G/env/lam"; GCCLIB="$E/lib/gcc/arm64-apple-darwin20.0.0/16.2.0"
F=(-std=c++20 -O3 -mcpu=native)
clang++ $F src/bench/bench_threads.cpp src/glam_c.cpp src/glam_isa.cpp src/glam_direct.cpp -Iinclude -o build/bench_threads
clang++ $F -c src/bench/bench_sens.cpp -o build/bench_sens.o
clang++ build/bench_sens.o build/ivlam2.o build/fat_*.o build/fwrap.o -L"$E/lib" -L"$GCCLIB" -lgfortran -lgcc -Wl,-rpath,"$E/lib" -o build/bench_sens 2>/dev/null || echo "ERR bench_sens build"
B=build/survey/bench_survey; export CSV=1; : > $R/survey_time.csv
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame; do
  echo "time $s $(date +%T)"; timeout 900 $B time data/time_$s.bin 7 2>/dev/null | grep '^clang' >> $R/survey_time.csv || echo "TIMEOUT/ERR time $s"
done
for s in mrev1 mrev5 mrev20 mrev100 mrev1000 mrev100000; do
  echo "mtime $s $(date +%T)"; timeout 1800 $B mtime data/time_$s.bin 7 2>/dev/null | grep '^clang' >> $R/survey_time.csv || echo "TIMEOUT/ERR mtime $s"
done
R=$R zsh validation/run_timing_same.sh m2
echo "TIMING_DONE $(date +%T)"
