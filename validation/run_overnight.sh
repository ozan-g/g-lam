#!/bin/zsh
# Unattended chain (survives the terminal): wait for the constructed sets, reinstall the package from
# this tree, run the heavy studies, then the timing suite on a quiet machine. Log: results/overnight.log
G="${0:A:h:h}"; cd "$G"; PY=${PY:-python3}
until grep -q "^DONE" data/val_construct.log 2>/dev/null; do sleep 30; done
echo "constructed sets done $(date)"
$PY -m pip install -q . 2>&1 | grep -v notice
PY=$PY zsh validation/run_heavy.sh > results/heavy.log 2>&1
echo "heavy done $(date)"
PY=$PY zsh validation/run_timing_same.sh m2
echo "timing done $(date)"
