"""60-digit reference for multi-revolution Lambert problems (prograde).

For each case with M >= 1: find x_M (the minimum of T(x) on (-1, 1)); if
T* >= T(x_M) solve on both sides. Branch convention:
  'L' = left root, x < x_M (the SHORT-period solution: smaller semi-major axis)
  'S' = right root, x > x_M (the LONG-period solution). The record names L/S are historical.
Each root is verified by propagating (r1, v1) for tof at 60 digits.

Usage: python ref_mrev.py <cases.bin> <out.ref.bin>
Output: int64 n, then n records of 15 doubles:
  {exists, v1L[3], v2L[3], v1S[3], v2S[3], verify_err_max}
"""
import struct
import sys
from multiprocessing import Pool

import mpmath as mp
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import ref  # noqa: E402  (propagate, DPS)

DPS = 60


def T_of_x(x, lam, s2, M):
    E = (x - 1) * (x + 1)
    y = mp.sqrt(s2 + lam * lam * x * x)
    sr = mp.sqrt(-E)
    psi = mp.atan2(sr * (y - lam * x), x * y - lam * E)
    return ((psi + M * mp.pi) / sr - x + lam * y) / (-E)


def bisect(f, lo, hi, n=230):
    flo = f(lo)
    for _ in range(n):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def solve_case(rec):
    mp.mp.dps = DPS
    r1 = [mp.mpf(float(a)) for a in rec[0:3]]
    r2 = [mp.mpf(float(a)) for a in rec[3:6]]
    tof = mp.mpf(float(rec[6]))
    theta = float(rec[7])
    M = int(rec[8])
    R1, R2 = mp.norm(r1), mp.norm(r2)
    c = mp.norm([r2[i] - r1[i] for i in range(3)])
    s = (R1 + R2 + c) / 2
    s2 = c / s
    lam = mp.sqrt(1 - s2) * (-1 if theta > float(mp.pi) else 1)
    T = mp.sqrt(2 / s ** 3) * tof
    eps = mp.mpf(10) ** -40
    # minimum of T on (-1,1): golden-section search on T, then refine dT/dx = 0
    a, b = -1 + eps, 1 - eps
    gr = (mp.sqrt(5) - 1) / 2
    for _ in range(160):
        c1 = b - gr * (b - a)
        c2 = a + gr * (b - a)
        if T_of_x(c1, lam, s2, M) < T_of_x(c2, lam, s2, M):
            b = c2
        else:
            a = c1
    xm = (a + b) / 2
    dT = lambda x: mp.diff(lambda q: T_of_x(q, lam, s2, M), x)
    try:
        xm = mp.findroot(dT, xm, tol=mp.mpf(10) ** -45)
    except Exception:
        pass
    Tmin = T_of_x(xm, lam, s2, M)
    if T < Tmin:
        return [0.0] + [float("nan")] * 12 + [0.0, float(Tmin - T)]
    f = lambda x: T_of_x(x, lam, s2, M) - T
    xL = bisect(f, -1 + eps, xm)
    xR = bisect(f, xm, 1 - eps)
    out = [1.0]
    verr = mp.mpf(0)
    h = [r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]]
    hn = mp.norm(h)
    n = [q / hn for q in h]
    if n[2] < 0:
        n = [-q for q in n]
    for x in (xL, xR):
        y = mp.sqrt(s2 + lam * lam * x * x)
        gamma = mp.sqrt(s / 2)
        rho = (R1 - R2) / c
        sig = mp.sqrt(1 - rho * rho)
        vr1 = gamma * ((lam * y - x) - rho * (lam * y + x)) / R1
        vr2 = -gamma * ((lam * y - x) + rho * (lam * y + x)) / R2
        vt = gamma * sig * (y + lam * x)
        ir1 = [q / R1 for q in r1]
        ir2 = [q / R2 for q in r2]
        it1 = [n[1] * ir1[2] - n[2] * ir1[1], n[2] * ir1[0] - n[0] * ir1[2], n[0] * ir1[1] - n[1] * ir1[0]]
        it2 = [n[1] * ir2[2] - n[2] * ir2[1], n[2] * ir2[0] - n[0] * ir2[2], n[0] * ir2[1] - n[1] * ir2[0]]
        v1 = [vr1 * ir1[i] + vt / R1 * it1[i] for i in range(3)]
        v2 = [vr2 * ir2[i] + vt / R2 * it2[i] for i in range(3)]
        rp = ref.propagate(r1, v1, tof)
        verr = max(verr, mp.norm([rp[i] - r2[i] for i in range(3)]) / R2)
        out += [float(q) for q in v1] + [float(q) for q in v2]
    return out + [float(verr), float(T - Tmin)]


def main():
    src, dst = sys.argv[1], sys.argv[2]
    with open(src, "rb") as f:
        (n,) = struct.unpack("<q", f.read(8))
        data = np.frombuffer(f.read(), dtype="<f8").reshape(n, 9)
    with Pool() as pool:
        out = pool.map(solve_case, [tuple(r) for r in data], chunksize=16)
    out = np.asarray(out, dtype="<f8")
    with open(dst, "wb") as f:
        f.write(struct.pack("<q", n))
        f.write(out[:, :14].tobytes())
    ex = out[:, 0] > 0
    print(f"{src}: {n} cases, {ex.sum()} with solutions, max verify err {out[ex, 13].max():.2e}")


if __name__ == "__main__":
    main()
