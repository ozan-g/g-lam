#!/bin/zsh
# 60-digit references (ref.py / ref_mrev.py) and independent 80-digit references (ref_uv.py) for the
# out-of-domain sets; comparison written to results/ref_independence_extreme.txt
G="${0:A:h:h}"; cd "$G"; P=${PY:-python3}; out=results/ref_independence_extreme.txt; : > $out
for s in ultralong ultrafast ratio sigma_tiny; do
  $P src/bench/ref.py data/acc_x_$s.bin data/acc_x_$s.ref.bin >> $out
  $P src/bench/ref_uv.py zero data/acc_x_$s.bin data/acc_x_$s.uvref.bin >> $out
  $P -I validation/compare_refs.py zero data/acc_x_$s.uvref.bin data/acc_x_$s.ref.bin >> $out
done
for s in mrev_hugeM mrev_edge mrev_tight; do
  $P src/bench/ref_mrev.py data/acc_x_$s.bin data/acc_x_$s.ref.bin >> $out
  $P src/bench/ref_uv.py mrev data/acc_x_$s.bin data/acc_x_$s.uvref.bin >> $out
  $P -I validation/compare_refs.py mrev data/acc_x_$s.uvref.bin data/acc_x_$s.ref.bin >> $out
done
echo DONE >> $out
