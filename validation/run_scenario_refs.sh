#!/bin/zsh
# 60-digit references for the mission-scenario accuracy samples -> data/scenarios/*_acc.ref.bin
G="${0:A:h:h}"; cd "$G"; P=${PY:-python3}; D=data/scenarios; out=results/scenario_refs.txt; : > $out
for s in earth_mars earth_venus earth_jupiter jupiter_moons leo_debris geo_iod geo_reloc; do
  $P src/bench/ref.py $D/${s}_zero_acc.bin $D/${s}_zero_acc.ref.bin >> $out
done
for s in jupiter_moons leo_debris geo_reloc; do
  $P src/bench/ref_mrev.py $D/${s}_mrev_acc.bin $D/${s}_mrev_acc.ref.bin >> $out
done
echo DONE >> $out
