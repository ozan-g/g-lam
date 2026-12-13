"""Compare two reference files (same layout): max relative velocity difference.
Usage: compare_refs.py zero|mrev a.bin b.bin"""
import struct, sys
import numpy as np
mode, fa, fb = sys.argv[1:4]
w = 7 if mode == "zero" else 14
def load(p):
    with open(p, "rb") as f:
        (n,) = struct.unpack("<q", f.read(8)); return np.frombuffer(f.read(), dtype="<f8").reshape(n, -1)[:, :w]
A, B = load(fa), load(fb)
n = min(len(A), len(B)); A, B = A[:n], B[:n]
def rel(a, b): return np.linalg.norm(a - b, axis=1) / np.linalg.norm(b, axis=1)
if mode == "zero":
    d = np.maximum(rel(A[:, 0:3], B[:, 0:3]), rel(A[:, 3:6], B[:, 3:6])); ex_mis = 0
else:
    ex_mis = int((A[:, 0] != B[:, 0]).sum()); ok = (A[:, 0] > 0) & (B[:, 0] > 0)
    d = np.zeros(n)
    for j in range(4):
        d[ok] = np.maximum(d[ok], rel(A[ok, 1 + 3 * j:4 + 3 * j], B[ok, 1 + 3 * j:4 + 3 * j]))
print(f"{fa}: n={n} max rel diff {d.max():.2e} median {np.median(d):.2e} existence mismatches {ex_mis}")
