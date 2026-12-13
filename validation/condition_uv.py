"""Conditioning floor per case (kappa) with the universal-variable machinery of geelam.validate:
the largest relative change of the exact solution(s) when any one of the 7 input doubles moves by
one ulp (see geelam.validate.conditioning). Faster equivalent of validation/condition.py (which uses
60-digit bisection on Lancaster's equation); the two agree (validation/run_condition.sh compares a
sample). inf: existence of an M-rev solution changes under the perturbation (undetermined).

Usage: python condition_uv.py zero|mrev <cases.bin> <out.cond.bin>
"""
import struct
import sys
from multiprocessing import Pool

import numpy as np

import geelam.validate as V

mp = V.mp


def one(args):
    mode, i, rec = args
    mp.mp.dps = V.DPS
    r1, r2, tof = list(rec[0:3]), list(rec[3:6]), rec[6]
    M = 0 if mode == "zero" else int(rec[8])
    try:
        zs, long_way, uv = V.uv_roots(r1, r2, tof, 1.0, M)
    except RuntimeError:
        return float("nan")
    if not zs:
        # no solution: undetermined if a 1-ulp change creates one, otherwise well-posed (kappa 0)
        y0 = np.array(r1 + r2 + [tof])
        for k in range(7):
            y = y0.copy(); y[k] = np.nextafter(y[k], np.inf)
            if V.uv_roots(list(y[:3]), list(y[3:6]), y[6], 1.0, M)[0]:
                return float("inf")
        return 0.0
    refs = [[float(x) for x in a + b] for a, b in (uv.velocities(z) for z in zs)]
    return V.conditioning(r1, r2, tof, long_way, M, zs, refs)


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
    print(f"{src}: kappa median {np.median(fin):.1e} p99 {np.quantile(fin, 0.99):.1e} max {fin.max():.1e}; "
          f"undetermined existence {int(np.isinf(k).sum())}; failed {int(np.isnan(k).sum())}")


if __name__ == "__main__":
    main()
