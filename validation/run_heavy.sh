#!/bin/zsh
# Everything CPU-heavy after the constructed sets exist (validation/run_construct.sh), in order:
#   1. conditioning floors (universal-variable kappa) for every accuracy set
#   2. real-body mission scenarios with 50-digit references
#   3. large-scale derivative validation (reference J and H by 60-digit central differences)
#   4. accuracy of every solver on every set
# PY: a Python with the g-lam package and mpmath installed.
G="${0:A:h:h}"; cd "$G"; PY=${PY:-python3}
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame x_ultralong x_ultrafast x_ratio x_sigma_tiny; do
  $PY validation/condition_uv.py zero data/acc_$s.bin data/acc_$s.cond.bin; done > results/conditioning.txt
for s in mrev1 mrev5 mrev20 mrev100 mrev1000 mrev10000 mrev100000 mrev_far1 mrev_far10 mrev_nearmin1 mrev_nearmin10 \
         mrev_nearsame1 mrev_nearsame10 x_mrev_hugeM x_mrev_edge x_mrev_tight; do
  $PY validation/condition_uv.py mrev data/acc_$s.bin data/acc_$s.cond.bin; done >> results/conditioning.txt
$PY validation/gen_scenarios_real.py 100000 3000 > results/scenarios_real_gen.txt
for f in data/scenarios/*_zero_acc.bin; do $PY validation/condition_uv.py zero $f ${f%.bin}.cond.bin; done >> results/conditioning.txt
for f in data/scenarios/*_mrev_acc.bin; do $PY validation/condition_uv.py mrev $f ${f%.bin}.cond.bin; done >> results/conditioning.txt
echo "DONE $(date)" >> results/conditioning.txt
{ $PY validation/sens_validate.py build zero 20000 11
  $PY validation/sens_validate.py build mrev 20000 12
  $PY validation/sens_validate.py build near_singular 5000 13
  $PY validation/sens_validate.py build hyperbolic 5000 14
  $PY validation/sens_validate.py build tof 5000 15
  for f in zero mrev near_singular hyperbolic tof; do $PY validation/sens_validate.py grade $f build/sens_dump_ivlam; done
  echo "DONE $(date)"; } > results/sensitivities_validation.txt 2>&1
zsh validation/run_accuracy_all.sh m2
echo "HEAVY DONE $(date)"
