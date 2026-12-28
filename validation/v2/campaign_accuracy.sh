#!/bin/zsh
# Accuracy of every solver on every set with g-lam 2.0, JOBS sets at a time (accuracy does not depend on load):
#   results/v2/accuracy_all_m2.csv   the main harness (build_same.sh), columns as in validation/run_accuracy_all.sh
#   results/v2/survey_acc.csv        the survey harness (build_survey.sh)
# About 30 min; the constructed tof_mrev set (Gooding at up to 1e8 revolutions) takes almost all of it.
# Usage: zsh validation/v2/campaign_accuracy.sh [JOBS]
G="${0:A:h:h:h}"; cd "$G"; J=${1:-6}; W=$(mktemp -d)
one() {  # mode, set
  local f=$2 r=${2%.bin}.ref.bin c=${2%.bin}.cond.bin o=$W/${2//\//_}; [[ -f $c ]] || c=
  export CSV=1
  timeout 3000 build/same_clang $1 $f $r $c 2>/dev/null | grep '^clang' > $o.main || echo "TIMEOUT/ERR main $f"
  [[ $1 == acc ]] && { timeout 3000 build/same1_clang acc $f $r $c 2>/dev/null | grep '^clang.*ivlam1' >> $o.main || echo "TIMEOUT/ERR ivlam1 $f"; }
  [[ $f == *tof_mrev* ]] && export SKIP=gooding
  timeout 3000 build/survey/bench_survey $1 $f $r $c 2>/dev/null | grep '^clang' > $o.survey || echo "TIMEOUT/ERR survey $f"
  echo "done $f $(date +%T)"
}
S=()
for f in data/val/*.bin data/acc_*.bin data/scenarios/*_acc.bin; do
  [[ $f == *.ref.bin || $f == *.cond.bin || $f == *.uvref.bin || ! -f ${f%.bin}.ref.bin ]] || S+=($f)
done
for f in $S; do
  while (( ${#jobstates} >= J )); do sleep 1; done
  if [[ $f == *mrev* ]]; then one macc $f & else one acc $f & fi
done
wait
mkdir -p results/v2
{ echo "compiler,set,solver,median,p99,p999,max,fails,n,exist_mismatch,fails_beyond_10kappa"; cat $W/*.main; } > results/v2/accuracy_all_m2.csv
cat $W/*.survey > results/v2/survey_acc.csv
rm -r $W; echo ACCURACY_DONE
