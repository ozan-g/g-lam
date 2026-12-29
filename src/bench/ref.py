"""High-precision reference solutions for a test-set file (zero-rev, prograde).

Solves Lambert's problem at 160 significant digits with mpmath, treating the
double-precision inputs in the file as exact, then independently verifies
each reference by propagating (r1, v1) for tof with a 160-digit universal-
variable Kepler propagator and checking the arrival position.

Usage: python ref.py <cases.bin> <out.ref.bin>
Output: int64 n, then n records of 7 doubles {v1[3], v2[3], verify_err}.
"""
import struct
import sys
from multiprocessing import Pool

import mpmath as mp
import numpy as np

# 60 digits were too few for hunt_nearpar, whose endpoints are as little as 1e-15 rad apart on nearly parabolic orbits: 17 of its 308
# references were wrong by up to 2.3e-11, and the arrival check below passed them (its error is relative to |r2|, not to the tiny
# chord). Every other set was unaffected: its references agree with ref_uv.py, or lie far from this corner.
DPS = 160


def tof_of_x(x, lam):
    """Izzo (2015) eq. 18, non-dimensional TOF T(x), N = 0."""
    one = mp.mpf(1)
    omx2 = one - x * x
    y = mp.sqrt(one - lam * lam * omx2)
    if omx2 > 0:
        psi = mp.acos(x * y + lam * omx2)
    else:
        psi = mp.acosh(x * y - lam * (x * x - 1))
    return (psi / mp.sqrt(abs(omx2)) - x + lam * y) / omx2


def solve_x(lam, T):
    """T(x) is strictly decreasing on (-1, inf) for N = 0: bracket + bisect in
    floats-of-mp, then Newton at full precision."""
    lo, hi = mp.mpf(-1) + mp.mpf(10) ** -30, mp.mpf("0.5")
    while tof_of_x(hi, lam) > T:
        lo, hi = hi, hi * 4
    for _ in range(60):  # bisection to ~1e-18 relative
        mid = (lo + hi) / 2
        if tof_of_x(mid, lam) > T:
            lo = mid
        else:
            hi = mid
    x = (lo + hi) / 2
    for _ in range(12):
        f = tof_of_x(x, lam) - T
        dx = mp.mpf(10) ** -25 * max(1, abs(x))
        df = (tof_of_x(x + dx, lam) - tof_of_x(x - dx, lam)) / (2 * dx)
        step = f / df
        x -= step
        if abs(step) < mp.mpf(10) ** (-DPS + 8) * max(1, abs(x)):
            break
    return x


def stumpff(z):
    if abs(z) < mp.mpf(10) ** -12:
        C = mp.mpf(1) / 2 - z / 24 + z * z / 720 - z ** 3 / 40320
        S = mp.mpf(1) / 6 - z / 120 + z * z / 5040 - z ** 3 / 362880
    elif z > 0:
        s = mp.sqrt(z)
        C = (1 - mp.cos(s)) / z
        S = (s - mp.sin(s)) / (s * z)
    else:
        s = mp.sqrt(-z)
        C = (mp.cosh(s) - 1) / (-z)
        S = (mp.sinh(s) - s) / (s * (-z))
    return C, S


def propagate(r0, v0, dt):
    r0m = mp.norm(r0)
    alpha = 2 / r0m - (v0[0] ** 2 + v0[1] ** 2 + v0[2] ** 2)
    rv = r0[0] * v0[0] + r0[1] * v0[1] + r0[2] * v0[2]

    def F(chi):
        """Returns (F, dF/dchi); dF/dchi = r(chi) > 0, so F is increasing."""
        z = alpha * chi * chi
        C, S = stumpff(z)
        f = rv * chi * chi * C + (1 - alpha * r0m) * chi ** 3 * S + r0m * chi - dt
        df = rv * chi * (1 - z * S) + (1 - alpha * r0m) * chi * chi * C + r0m
        return f, df

    lo, hi = mp.mpf(0), mp.mpf(1)
    while F(hi)[0] < 0:
        lo, hi = hi, hi * 2
    # safeguarded Newton: stays inside the shrinking bracket, cannot diverge
    chi = (lo + hi) / 2
    tol = mp.mpf(10) ** (-DPS + 5)
    for _ in range(2000):
        f, df = F(chi)
        if f < 0:
            lo = chi
        else:
            hi = chi
        nx = chi - f / df
        if not (lo < nx < hi):
            nx = (lo + hi) / 2
        if abs(nx - chi) <= tol * abs(nx) or hi - lo <= tol * abs(hi):
            chi = nx
            break
        chi = nx
    z = alpha * chi * chi
    C, S = stumpff(z)
    f = 1 - chi * chi / r0m * C
    g = dt - chi ** 3 * S
    return [f * r0[i] + g * v0[i] for i in range(3)]


def solve_case(rec):
    mp.mp.dps = DPS
    r1 = [mp.mpf(float(a)) for a in rec[0:3]]
    r2 = [mp.mpf(float(a)) for a in rec[3:6]]
    tof = mp.mpf(float(rec[6]))
    theta = float(rec[7])
    R1, R2 = mp.norm(r1), mp.norm(r2)
    c = mp.norm([r2[i] - r1[i] for i in range(3)])
    s = (R1 + R2 + c) / 2
    h = [r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]]
    hn = mp.norm(h)
    n = [q / hn for q in h]
    if n[2] < 0:  # prograde normal has positive z by construction of the sets
        n = [-q for q in n]
    lam = mp.sqrt(1 - c / s)
    if theta > float(mp.pi):
        lam = -lam
    T = mp.sqrt(2 / s ** 3) * tof
    x = solve_x(lam, T)
    y = mp.sqrt(1 - lam * lam * (1 - x * x))
    gamma = mp.sqrt(s / 2)
    rho = (R1 - R2) / c
    sigma = mp.sqrt(1 - rho * rho)
    vr1 = gamma * ((lam * y - x) - rho * (lam * y + x)) / R1
    vr2 = -gamma * ((lam * y - x) + rho * (lam * y + x)) / R2
    vt = gamma * sigma * (y + lam * x)
    ir1 = [q / R1 for q in r1]
    ir2 = [q / R2 for q in r2]
    it1 = [n[1] * ir1[2] - n[2] * ir1[1], n[2] * ir1[0] - n[0] * ir1[2], n[0] * ir1[1] - n[1] * ir1[0]]
    it2 = [n[1] * ir2[2] - n[2] * ir2[1], n[2] * ir2[0] - n[0] * ir2[2], n[0] * ir2[1] - n[1] * ir2[0]]
    v1 = [vr1 * ir1[i] + vt / R1 * it1[i] for i in range(3)]
    v2 = [vr2 * ir2[i] + vt / R2 * it2[i] for i in range(3)]
    rp = propagate(r1, v1, tof)
    err = mp.norm([rp[i] - r2[i] for i in range(3)]) / R2
    return [float(q) for q in v1] + [float(q) for q in v2] + [float(err)]


def main():
    src, dst = sys.argv[1], sys.argv[2]
    with open(src, "rb") as f:
        (n,) = struct.unpack("<q", f.read(8))
        data = np.frombuffer(f.read(), dtype="<f8").reshape(n, 8)
    with Pool() as pool:
        out = pool.map(solve_case, [tuple(r) for r in data], chunksize=64)
    out = np.asarray(out, dtype="<f8")
    with open(dst, "wb") as f:
        f.write(struct.pack("<q", n))
        f.write(out.tobytes())
    print(f"{src}: {n} refs, max verify err {out[:, 6].max():.2e}")


if __name__ == "__main__":
    main()
