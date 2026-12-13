"""Validate g-lam's exact sensitivities against 60-digit central finite differences.

The reference Lambert solver below takes mpmath inputs directly (so perturbations far below
double precision are honoured), handles M >= 0 and both multi-rev branches, and is independent
of g-lam (bisection on Lancaster's T(x) with psi from atan2 / asinh).

Usage: python sens_ref.py <sens_dump binary> [n_cases]
"""
import subprocess
import sys
from multiprocessing import Pool

import mpmath as mp
import numpy as np

DPS = 60


def T_of_x(x, lam, s2, M):
    E = (x - 1) * (x + 1)
    y = mp.sqrt(s2 + lam * lam * x * x)
    sr = mp.sqrt(abs(E))
    eta = y - lam * x
    if E < 0:
        psi = mp.atan2(sr * eta, x * y - lam * E)
        return ((psi + M * mp.pi) / sr - x + lam * y) / (-E)
    return (x - lam * y - mp.asinh(sr * eta) / sr) / E


def bisect(f, lo, hi, n=260):
    flo = f(lo)
    for _ in range(n):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def solve(y, M, branch):
    """y = [r1(3), r2(3), tof] as mpf. Returns 6 velocity components (prograde, mu = 1)."""
    r1, r2, tof = y[0:3], y[3:6], y[6]
    R1, R2 = mp.sqrt(sum(q * q for q in r1)), mp.sqrt(sum(q * q for q in r2))
    c = mp.sqrt(sum((r2[i] - r1[i]) ** 2 for i in range(3)))
    s = (R1 + R2 + c) / 2
    s2 = c / s
    h = [r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]]
    sgn = -1 if h[2] < 0 else 1
    lam = sgn * mp.sqrt(1 - s2)
    T = mp.sqrt(2 / s ** 3) * tof
    eps = mp.mpf(10) ** -45
    f = lambda x: T_of_x(x, lam, s2, M) - T
    if M == 0:
        hi = mp.mpf("0.5")
        while T_of_x(hi, lam, s2, 0) > T:
            hi *= 4
        x = bisect(f, -1 + eps, hi)
    else:
        a, b = -1 + eps, 1 - eps
        gr = (mp.sqrt(5) - 1) / 2
        for _ in range(200):
            c1, c2 = b - gr * (b - a), a + gr * (b - a)
            if T_of_x(c1, lam, s2, M) < T_of_x(c2, lam, s2, M):
                b = c2
            else:
                a = c1
        xm = (a + b) / 2
        x = bisect(f, -1 + eps, xm) if branch < 0 else bisect(f, xm, 1 - eps)
    yy = mp.sqrt(s2 + lam * lam * x * x)
    gamma = mp.sqrt(s / 2)
    rho = (R1 - R2) / c
    sig = mp.sqrt(1 - rho * rho)
    vr1 = gamma * ((lam * yy - x) - rho * (lam * yy + x)) / R1
    vr2 = -gamma * ((lam * yy - x) + rho * (lam * yy + x)) / R2
    vt = gamma * sig * (yy + lam * x)
    hn = mp.sqrt(sum(q * q for q in h))
    n = [sgn * q / hn for q in h]
    out = []
    for r, R, vr in ((r1, R1, vr1), (r2, R2, vr2)):
        ir = [q / R for q in r]
        it = [n[1] * ir[2] - n[2] * ir[1], n[2] * ir[0] - n[0] * ir[2], n[0] * ir[1] - n[1] * ir[0]]
        out += [vr * ir[i] + vt / R * it[i] for i in range(3)]
    return out


def ref_derivs(args):
    y0, M, br = args
    mp.mp.dps = DPS
    y = [mp.mpf(v) for v in y0]
    scale = [max(abs(v), mp.mpf(1)) for v in y]
    h1 = [mp.mpf(10) ** -20 * sc for sc in scale]
    h2 = [mp.mpf(10) ** -12 * sc for sc in scale]
    def at(d):
        return solve([y[i] + d.get(i, 0) for i in range(7)], M, br)
    J = np.zeros((6, 7)); H = np.zeros((6, 7, 7))
    base = at({})
    for i in range(7):
        p, m = at({i: h1[i]}), at({i: -h1[i]})
        for j in range(6):
            J[j, i] = float((p[j] - m[j]) / (2 * h1[i]))
    for i in range(7):
        p, m = at({i: h2[i]}), at({i: -h2[i]})
        for j in range(6):
            H[j, i, i] = float((p[j] - 2 * base[j] + m[j]) / (h2[i] ** 2))
        for k in range(i + 1, 7):
            pp, pm, mp_, mm = at({i: h2[i], k: h2[k]}), at({i: h2[i], k: -h2[k]}), at({i: -h2[i], k: h2[k]}), at({i: -h2[i], k: -h2[k]})
            for j in range(6):
                v = float((pp[j] - pm[j] - mp_[j] + mm[j]) / (4 * h2[i] * h2[k]))
                H[j, i, k] = H[j, k, i] = v
    return J, H


def cases(n, rng):
    out = []
    kinds = ["zero", "zero-hyp", "zero-near0", "mrev1L", "mrev1S", "mrev10L", "mrev10S", "nearsame"]
    for q in range(n):
        kind = kinds[q % len(kinds)]
        r2m = 10 ** rng.uniform(np.log10(0.3), np.log10(3))
        th = rng.uniform(0.2, 2 * np.pi - 0.2)
        if kind == "zero-near0":
            th = 10 ** rng.uniform(-5, -2)
        if kind == "nearsame":
            r2m = 1 + 10 ** rng.uniform(-6, -3); th = 10 ** rng.uniform(-6, -3)
        inc, raan, ph = rng.uniform(-1.2, 1.2), rng.uniform(0, 2 * np.pi), rng.uniform(0, 2 * np.pi)
        def rot(v):
            y1, z1 = v[1] * np.cos(inc), v[1] * np.sin(inc)
            return [v[0] * np.cos(raan) - y1 * np.sin(raan), v[0] * np.sin(raan) + y1 * np.cos(raan), z1]
        r1 = rot([np.cos(ph), np.sin(ph), 0]); r2 = rot([r2m * np.cos(ph + th), r2m * np.sin(ph + th), 0])
        c = np.linalg.norm(np.subtract(r2, r1)); s = (1 + r2m + c) / 2
        tscale = np.sqrt(s ** 3 / 2)
        if kind.startswith("mrev"):
            M = 1 if "1" == kind[4] and kind[5] in "LS" else 10
            br = -1 if kind.endswith("L") else 1
            T = (M * np.pi + 2.0) * rng.uniform(1.3, 3.0)
        else:
            M, br = 0, 0
            T = rng.uniform(0.05, 0.4) if kind == "zero-hyp" else rng.uniform(0.8, 12.0)
        out.append((kind, [float(v) for v in r1 + r2 + [T * tscale]], M, br))
    return out


def main():
    exe = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 24
    rng = np.random.default_rng(42)
    cs = cases(n, rng)
    inp = "\n".join(" ".join(repr(v) for v in y) + f" {M} {br}" for _, y, M, br in cs)
    lines = [l for l in subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout.split("\n") if l[:2] in ("0 ", "1 ")]
    with Pool() as P:
        refs = P.map(ref_derivs, [(y, M, br) for _, y, M, br in cs])
    worst = {}
    for (kind, y, M, br), line, (J, H) in zip(cs, lines, refs):
        a = np.array([float(t) for t in line.split()])
        if a[0] != 1:
            print("solver failed on", kind); continue
        Jg = a[7:49].reshape(6, 7); Hg = a[49:].reshape(6, 7, 7)
        eJ = np.max(np.abs(Jg - J)) / np.max(np.abs(J))
        eH = np.max(np.abs(Hg - H)) / np.max(np.abs(H))
        w = worst.setdefault(kind, [0, 0]); w[0] = max(w[0], eJ); w[1] = max(w[1], eH)
    print("| case type | max rel. error, first derivatives | max rel. error, second derivatives |")
    print("|---|---|---|")
    for k, (eJ, eH) in worst.items():
        print(f"| {k} | {eJ:.1e} | {eH:.1e} |")


if __name__ == "__main__":
    main()
