#!/bin/zsh
# Survey solvers (EXCALI among them) on the 2.6 M constructed sets data/val/ (accuracy only).
# Output: results/survey/acc_val.csv, results/survey/run_val.log. Every step is time-limited.
G="${0:A:h:h}"; cd "$G"; B=build/survey/bench_survey; D=data/val; R=results/survey
export CSV=1
: > $R/acc_val.csv
for s in zero hyperbolic tof_zero near_singular_zero; do
  echo "acc $s $(date +%T)"; timeout 2400 $B acc $D/$s.bin $D/$s.ref.bin $D/$s.cond.bin | grep '^clang' >> $R/acc_val.csv || echo "TIMEOUT/ERR acc $s"
done
for s in mrev tof_mrev near_singular_mrev; do
  # Gooding's cost grows with M (up to 1e8 in tof_mrev): skipped there, its main-campaign row stands
  [[ $s == tof_mrev ]] && export SKIP=gooding || unset SKIP
  echo "macc $s $(date +%T)"; timeout 2400 $B macc $D/$s.bin $D/$s.ref.bin $D/$s.cond.bin | grep '^clang' >> $R/acc_val.csv || echo "TIMEOUT/ERR macc $s"
done
echo VAL_DONE
