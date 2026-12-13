#!/bin/zsh
# Build the independent universal-variable references for every accuracy set and compare them
# with the Lancaster-variable references. Output: results/ref_independence.txt
G="${0:A:h:h}"; cd "$G"; P=${PY:-python3}
out=results/ref_independence.txt; : > $out
for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame; do
  [[ -f data/acc_$s.uvref.bin ]] || $P src/bench/ref_uv.py zero data/acc_$s.bin data/acc_$s.uvref.bin >> $out
  $P -I validation/compare_refs.py zero data/acc_$s.uvref.bin data/acc_$s.ref.bin >> $out
done
for s in mrev1 mrev5 mrev20 mrev100 mrev1000 mrev10000 mrev100000 mrev_nearmin1 mrev_nearmin10 mrev_far1 mrev_far10 mrev_nearsame1 mrev_nearsame10; do
  [[ -f data/acc_$s.uvref.bin ]] || $P src/bench/ref_uv.py mrev data/acc_$s.bin data/acc_$s.uvref.bin >> $out
  $P -I validation/compare_refs.py mrev data/acc_$s.uvref.bin data/acc_$s.ref.bin >> $out
done
echo DONE >> $out
