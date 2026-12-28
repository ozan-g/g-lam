#!/bin/zsh
# Survey sweep: accuracy on every stored set, then timing. Output: results/survey/{acc,time}.csv
G="${0:A:h:h}"; cd "$G"; B=build/survey/bench_survey; D=data; R=${R:-results/survey}
export CSV=1
: > $R/acc.csv; : > $R/time.csv
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame x_ratio x_sigma_tiny x_ultrafast x_ultralong; do
  echo "acc $s $(date +%T)"; timeout 900 $B acc $D/acc_$s.bin $D/acc_$s.ref.bin $D/acc_$s.cond.bin | grep '^clang' >> $R/acc.csv || echo "TIMEOUT/ERR acc $s"
done
for s in mrev1 mrev5 mrev20 mrev100 mrev1000 mrev10000 mrev100000 mrev_nearmin1 mrev_nearmin10 mrev_far1 mrev_far10 mrev_nearsame1 mrev_nearsame10 x_mrev_edge x_mrev_hugeM x_mrev_tight; do
  echo "macc $s $(date +%T)"; timeout 900 $B macc $D/acc_$s.bin $D/acc_$s.ref.bin $D/acc_$s.cond.bin | grep '^clang' >> $R/acc.csv || echo "TIMEOUT/ERR macc $s"
done
echo "load before timing: $(uptime)"
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame; do
  echo "time $s $(date +%T)"; timeout 900 $B time $D/time_$s.bin 7 | grep '^clang' >> $R/time.csv || echo "TIMEOUT/ERR time $s"
done
for s in mrev1 mrev5 mrev20 mrev100 mrev1000 mrev100000; do
  echo "mtime $s $(date +%T)"; timeout 1800 $B mtime $D/time_$s.bin 7 | grep '^clang' >> $R/time.csv || echo "TIMEOUT/ERR mtime $s"
done
echo "load after timing: $(uptime)"
echo SURVEY_DONE
