"""Existence decisions on the tight near-minimum set (data/acc_x_mrev_tight.bin): for every problem
where a solver's decision (solution exists / not) differs from the 50-digit reference, the relative
distance of the time of flight from the exact minimum time T_min(M) of the double inputs.
Usage: python validation/tight_existence.py"""
import struct
from multiprocessing import Pool
import numpy as np
import geelam
import geelam.validate as V
mp = V.mp


def tmin_gap(rec):
    mp.mp.dps = V.DPS
    r1, r2, tof, M = list(rec[:3]), list(rec[3:6]), rec[6], int(rec[8])
    hz = r1[0] * r2[1] - r1[1] * r2[0]
    uv = V.UV(r1, r2, tof, 1.0, hz < 0)
    lo, hi = (2 * mp.pi * M) ** 2, (2 * mp.pi * (M + 1)) ** 2
    eps = mp.mpf(10) ** -(mp.mp.dps - 12)
    zm = V._golden_min(lambda z: uv.t(z), lo * (1 + eps), hi * (1 - eps), mp.mpf(10) ** -(mp.mp.dps // 2))
    return float((mp.mpf(tof) - uv.t(zm)) / uv.t(zm))


def main():
    d = open("data/acc_x_mrev_tight.bin", "rb").read(); n = struct.unpack("<q", d[:8])[0]
    C = np.frombuffer(d[8:], "<f8").reshape(n, 9)
    R = np.frombuffer(open("data/acc_x_mrev_tight.ref.bin", "rb").read()[8:], "<f8").reshape(n, 14)
    with Pool() as P:
        gap = np.array(P.map(tmin_gap, [tuple(c) for c in C], chunksize=8))
    ex = R[:, 0] > 0
    g = np.array([geelam.max_revolutions(c[:3], c[3:6], c[6]) >= int(c[8]) for c in C])
    wrong = g != ex
    print(f"{n} problems; reference: {ex.sum()} with solutions. |tof/T_min - 1|: median {np.median(np.abs(gap)):.1e}, max {np.abs(gap).max():.1e}")
    print(f"g-lam existence decisions differing from the reference: {wrong.sum()}")
    if wrong.any():
        a = np.abs(gap[wrong])
        print(f"  their |tof/T_min - 1|: max {a.max():.2e}, median {np.median(a):.2e}; > 1e-14: {(a > 1e-14).sum()}, > 1e-13: {(a > 1e-13).sum()}, > 1e-12: {(a > 1e-12).sum()}")
        print(f"  g-lam says exists but reference not: {(g & ~ex).sum()}; reference exists, g-lam not: {(~g & ex).sum()}")
    for lim in (1e-15, 1e-14, 1e-13, 1e-12, 1e-11):
        s = np.abs(gap) > lim
        print(f"  problems with |gap| > {lim:.0e}: {s.sum():5d}, g-lam decision wrong: {(wrong & s).sum()}")


if __name__ == "__main__":
    main()
