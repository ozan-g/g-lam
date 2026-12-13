#!/bin/zsh
# Build every large-scale constructed validation set (about 2.6 million problems; about 3 h on the 8 cores of an M2).
# Needs the g-lam Python package installed (pip install .) and mpmath.
#   PY=/path/to/python zsh validation/run_construct.sh
G="${0:A:h:h}"; cd "$G"; PY=${PY:-python3}   # G: repository root
$PY -I validation/construct_sets.py zero 1000000 1 ${WORKERS:-}
$PY -I validation/construct_sets.py mrev 1000000 2 ${WORKERS:-}
$PY -I validation/construct_sets.py near_singular 200000 3 ${WORKERS:-}
$PY -I validation/construct_sets.py hyperbolic 200000 4 ${WORKERS:-}
$PY -I validation/construct_sets.py tof 200000 5 ${WORKERS:-}
echo "DONE $(date)"
