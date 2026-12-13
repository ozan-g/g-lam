#!/bin/zsh
# Accuracy and failures of every solver on every set, in one harness (build/same_clang), with the
# conditioning floors -> results/accuracy_all_<tag>.csv
# columns: compiler,set,solver,median,p99,p99.9,max,fails(>1e-8 or unsolved),n,existence_mismatches,fails_beyond_10kappa
G="${0:A:h:h}"; cd "$G"; T=${1:-m2}; out=results/accuracy_all_$T.csv
echo "compiler,set,solver,median,p99,p999,max,fails,n,exist_mismatch,fails_beyond_10kappa" > $out
# every call is time-limited (LIMIT seconds; normal calls take well under a minute), so one bad case
# cannot stall the chain; a limit hit is logged to results/chain_events.log and the set is skipped
LIMIT=${LIMIT:-1800}; ev=results/chain_events.log
lim() { timeout $LIMIT "$@"; local r=$?; (( r == 124 )) && echo "TIMEOUT $(date +%H:%M) accuracy: $*" >> $ev; return 0; }
run() {  # mode cases ref
  local c=${2%.bin}.cond.bin; [[ -f $c ]] || c=
  CSV=1 lim ./build/same_clang $1 $2 $3 $c 2>/dev/null | grep -v -i "ivlam rout\|reading\|loaded\|loading" >> $out
  [[ $1 == acc ]] && CSV=1 lim ./build/same1_clang acc $2 $3 $c 2>/dev/null | grep ivlam1 >> $out
}
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame x_ultralong x_ultrafast x_ratio x_sigma_tiny; do
  run acc data/acc_$s.bin data/acc_$s.ref.bin; done
for s in mrev1 mrev5 mrev20 mrev100 mrev1000 mrev10000 mrev100000 mrev_far1 mrev_far10 mrev_nearmin1 mrev_nearmin10 \
         mrev_nearsame1 mrev_nearsame10 x_mrev_hugeM x_mrev_edge x_mrev_tight; do
  run macc data/acc_$s.bin data/acc_$s.ref.bin; done
for f in data/scenarios/*_zero_acc.bin; do run acc $f ${f%.bin}.ref.bin; done
for f in data/scenarios/*_mrev_acc.bin; do run macc $f ${f%.bin}.ref.bin; done
for f in data/val/*.bin; do
  [[ $f == *.ref.bin || $f == *.cond.bin ]] && continue
  if [[ $f == *mrev* ]]; then run macc $f ${f%.bin}.ref.bin; else run acc $f ${f%.bin}.ref.bin; fi
done
echo "DONE $(date)" >> $out
