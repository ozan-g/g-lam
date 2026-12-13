"""Conditioning floor per case: how much the EXACT solution moves when every input (r1, r2, tof)
is moved by exactly one ulp (np.nextafter), one input at a time (7 perturbed problems per case);
kappa is the largest relative change of v1 or v2 (both branches for multi-rev). No
double-precision solver can be expected to beat this. If a perturbation changes
whether an M-rev solution exists, kappa = inf (existence is not determined by the double inputs).

Usage: python condition.py zero|mrev <cases.bin> <out.cond.bin>   (out: int64 n, n doubles)
"""
import struct, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 2)[0] + "/src/bench")
import ref, ref_mrev  # noqa: E402


def one(args):
    mode, i, rec = args
    rng = np.random.default_rng(1000 + i)
    solve = ref.solve_case if mode == "zero" else ref_mrev.solve_case
    base = np.array(solve(tuple(rec)))
    worst = 0.0
    # one input at a time, moved by exactly one ulp. (Moving all at once can underestimate kappa:
    # an r1 and an r2 component moved the same way cancel exactly in the chord. An earlier version
    # also multiplied by 1 + U(-1.1e-16, 1.1e-16), which rounds back to 1 for about half the draws.)
    for k in range(7):
        p = np.array(rec, dtype=float).copy()
        p[k] = np.nextafter(p[k], np.inf)
        v = np.array(solve(tuple(p)))
        if mode == "zero":
            pairs = [(v[0:3], base[0:3]), (v[3:6], base[3:6])]
        else:
            if (v[0] > 0) != (base[0] > 0):
                return float("inf")
            if base[0] <= 0:
                continue
            pairs = [(v[1 + 3 * j:4 + 3 * j], base[1 + 3 * j:4 + 3 * j]) for j in range(4)]
        for a, b in pairs:
            worst = max(worst, np.linalg.norm(a - b) / np.linalg.norm(b))
    return worst


def main():
    mode, src, dst = sys.argv[1:4]
    w = 8 if mode == "zero" else 9
    d = open(src, "rb").read()
    n = struct.unpack("<q", d[:8])[0]
    C = np.frombuffer(d[8:], "<f8").reshape(n, w)
    with Pool() as P:
        k = np.array(P.map(one, [(mode, i, tuple(C[i])) for i in range(n)], chunksize=8))
    with open(dst, "wb") as f:
        f.write(struct.pack("<q", n)); f.write(k.astype("<f8").tobytes())
    fin = k[np.isfinite(k)]
    print(f"{src}: kappa median {np.median(fin):.1e} p99 {np.quantile(fin, 0.99):.1e} max {fin.max():.1e}; ill-posed existence {int((~np.isfinite(k)).sum())}")


if __name__ == "__main__":
    main()
