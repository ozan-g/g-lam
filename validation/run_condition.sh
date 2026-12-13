#!/bin/zsh
# Conditioning floors for the hard sets -> data/*.cond.bin, summary results/conditioning.txt
G="${0:A:h:h}"; cd "$G"; P=${PY:-python3}; out=results/conditioning.txt; : > $out
for s in nearsame near180 x_sigma_tiny; do $P validation/condition.py zero data/acc_$s.bin data/acc_$s.cond.bin >> $out; done
for s in mrev_nearmin1 mrev_nearmin10 mrev_nearsame1 mrev_nearsame10 x_mrev_tight; do $P validation/condition.py mrev data/acc_$s.bin data/acc_$s.cond.bin >> $out; done
echo DONE >> $out
