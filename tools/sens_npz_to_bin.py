"""Convert data/val/sens_<family>.npz (validation/sens_validate.py build) to the flat binary read by
src/bench/sens_grade.cpp: int64 n, then y (n x 9), J (n x 6 x 7), H (n x 6 x 7 x 7), all float64.
Usage: python tools/sens_npz_to_bin.py data/val/sens_tof.npz data/val/sens_tof.bin"""
import sys

import numpy as np

d = np.load(sys.argv[1])
y, J, H = (np.ascontiguousarray(d[k], dtype="<f8") for k in ("y", "J", "H"))
n = len(y)
assert y.shape == (n, 9) and J.shape == (n, 6, 7) and H.shape == (n, 6, 7, 7)
with open(sys.argv[2], "wb") as f:
    np.array([n], dtype="<i8").tofile(f)
    for a in (y, J, H):
        a.tofile(f)
print(f"{sys.argv[2]}: {n} solutions")
