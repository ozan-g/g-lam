#!/bin/zsh
# Full ablation run -> results/ablation_<tag>.csv (tag default m2). Needs a quiet machine.
G="${0:A:h:h}"; cd "$G"; T=${1:-m2}; out=results/ablation_$T.csv
echo "set,variant,kind,a,b,c,d,e,f,g" > $out
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame; do
  ./build/bench_abl acc data/acc_$s.bin data/acc_$s.ref.bin >> $out
done
for s in mrev1 mrev5 mrev100 mrev10000 mrev_nearmin1 mrev_far1 mrev_nearsame1; do
  ./build/bench_abl macc data/acc_$s.bin data/acc_$s.ref.bin >> $out
done
echo "load before timing: $(sysctl -n vm.loadavg)" >&2
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame; do
  ./build/bench_abl time data/time_$s.bin 9 >> $out
done
for s in mrev1 mrev5 mrev100 mrev100000; do ./build/bench_abl mtime data/time_$s.bin 9 >> $out; done
for M in 10 100 1000; do ./build/bench_abl all data/acc_main.bin $M 5 | sed "s|^data/acc_main.bin|solve_all_M$M|" >> $out; done
echo "load after timing: $(sysctl -n vm.loadavg)" >&2
