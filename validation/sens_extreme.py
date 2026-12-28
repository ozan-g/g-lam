# SPDX-License-Identifier: Apache-2.0
"""Derivatives of geelam near 0 and 180 degrees, at every ratio of the radii, and for short chords, against central
differences of a 160-digit solution (independent of the solver, which only supplies the starting point of Newton's
method). Errors are taken block by block (v1, v2 by r1, r2, tof): the largest entry of the whole matrix would hide
errors in the small blocks when the radii differ much.

    python validation/sens_extreme.py [--n 40] [--hessian] [--seed 1]     table of errors
    python validation/sens_extreme.py --write-tests                       tests/data/sens_extreme.csv
"""
import argparse
import math
import os
from multiprocessing import Pool

import mpmath as mp
import numpy as np

import geelam

DPS = 160


def _dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def _root(lam, s2, T, M, x, branch=0):
    """Newton from x; branch -1 / +1: only the root where T(x) falls / rises (short / long period)."""
    if abs(x - 1) < 1e-9:  # the formulas are 0/0 at the parabola
        x = 1 - mp.mpf(10) ** -9
    if x <= -1:  # wrong sign tried for a hyperbola
        return None
    for _ in range(80):
        y = mp.sqrt(s2 + lam * lam * x * x); E = (x - 1) * (x + 1); sr = mp.sqrt(abs(E)); eta = y - lam * x
        if E < 0:
            t = ((mp.atan2(sr * eta, x * y - lam * E) + M * mp.pi) / sr - x + lam * y) / (-E)
        else:
            t = (x - lam * y - mp.asinh(sr * eta) / sr) / E
        dx = (t - T) * (-E) / (3 * t * x - 2 + 2 * lam**3 * x / y)
        x -= dx
        if x <= -1 or (M and x >= 1):
            return None
        if abs(dx) <= mp.mpf(10) ** (-0.8 * DPS) * abs(x):
            slope = (3 * t * x - 2 + 2 * lam**3 * x / y) / (-E)
            return x if not branch or slope * branch > 0 else None
    return None


def velocity(y, M, x0, branch=0):
    """(v1, v2) and x for mp inputs y = (r1, r2, tof), mu = 1, prograde, from a nearby x0."""
    r1, r2, t = y[:3], y[3:6], y[6]
    R1, R2 = mp.sqrt(_dot(r1, r1)), mp.sqrt(_dot(r2, r2))
    d = [b - a for a, b in zip(r1, r2)]
    c = mp.sqrt(_dot(d, d)); s = (R1 + R2 + c) / 2
    h = [r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]]
    sg = -1 if h[2] < 0 else 1
    s2 = c / s; lam = sg * mp.sqrt((R1 * R2 + _dot(r1, r2)) / 2) / s
    x = _root(lam, s2, t * mp.sqrt(2 / s) / s, M, x0, branch)
    if x is None:
        return None, None
    yy = mp.sqrt(s2 + lam * lam * x * x); g = mp.sqrt(s / 2); rho = (R1 - R2) / c; ly = lam * yy
    vr = (g * ((ly - x) - rho * (ly + x)) / R1, -g * ((ly - x) + rho * (ly + x)) / R2)
    vt = g * mp.sqrt(1 - rho * rho) * (yy + lam * x); hn = mp.sqrt(_dot(h, h)); n = [sg * q / hn for q in h]
    out = []
    for r, R, w in ((r1, R1, vr[0]), (r2, R2, vr[1])):
        u = [q / R for q in r]
        tr = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]]
        out += [w * u[i] + vt / R * tr[i] for i in range(3)]
    return out, x


def reference(a):
    """v, J and (optionally) H of one problem (y, M, branch, second), or None without a solution."""
    y0, M, br, second = a
    mp.mp.dps = DPS
    y = [mp.mpf(v) for v in y0]
    try:
        vg = np.concatenate(geelam.solve(y0[:3], y0[3:6], y0[6], M=M, branch=br))
    except geelam.NoSolutionError:
        return None
    r1 = np.array(y0[:3]); r2 = np.array(y0[3:6])
    c = np.linalg.norm(r2 - r1); n1, n2 = np.linalg.norm(r1), np.linalg.norm(r2); s = (n1 + n2 + c) / 2
    x2 = 1 - s / 2 * (2 / n1 - vg[:3] @ vg[:3] if n1 > n2 else 2 / n2 - vg[3:] @ vg[3:])  # at the larger radius: no cancellation
    side = 0 if M == 0 else -1 if br == "short" else 1
    best = None
    for sign in (1, -1):
        b, x = velocity(y, M, mp.mpf(sign * math.sqrt(max(x2, 1e-12))), side)
        if b is not None:
            e = np.linalg.norm(np.array([float(q) for q in b]) - vg) / np.linalg.norm(vg)
            if best is None or e < best[0]:
                best = (e, b, x)
    if best is None or best[0] > 1e-6:
        return None
    _, base, x = best
    sc = [min(n1, c)] * 3 + [min(n2, c)] * 3 + [y0[6]]

    def at(d, h):
        return velocity([y[i] + d.get(i, 0) * h * mp.mpf(sc[i]) for i in range(7)], M, x)[0]
    J = np.zeros((6, 7)); H = np.zeros((6, 7, 7)) if second else None
    h = mp.mpf(10) ** -45
    for i in range(7):
        p, m = at({i: 1}, h), at({i: -1}, h)
        for j in range(6):
            J[j, i] = float((p[j] - m[j]) / (2 * h * mp.mpf(sc[i])))
    if second:
        h = mp.mpf(10) ** -30
        for i in range(7):
            p, m = at({i: 1}, h), at({i: -1}, h)
            for j in range(6):
                H[j, i, i] = float((p[j] - 2 * base[j] + m[j]) / (h * mp.mpf(sc[i])) ** 2)
            for k in range(i + 1, 7):
                a_, b_, c_, d_ = (at({i: u, k: w}, h) for u, w in ((1, 1), (1, -1), (-1, 1), (-1, -1)))
                for j in range(6):
                    H[j, i, k] = H[j, k, i] = float((a_[j] - b_[j] - c_[j] + d_[j]) / (4 * h * h * mp.mpf(sc[i]) * mp.mpf(sc[k])))
    return np.array([float(b) for b in base]), J, H


def draw(family, p, rng):
    """family '0' / '180' / 'mid': radius ratio p, angle 1e-7 to 0.05 rad from 0 / 180 deg, or in between; 'short': chord p."""
    q = np.linalg.qr(rng.normal(size=(3, 3)))[0]; u, w = q[:, 0], q[:, 1]
    if np.cross(u, w)[2] < 0:
        w = -w
    if family == "short":
        a = 10 ** rng.uniform(-6, 0) if rng.random() < 0.6 else rng.uniform(0, 2 * math.pi)  # often nearly radial
        r1 = u; r2 = u + p * (math.cos(a) * u * rng.choice([-1, 1]) + math.sin(a) * w * rng.choice([-1, 1]))
    else:
        e = 10 ** rng.uniform(-7, math.log10(0.05))
        th = {"0": e, "180": math.pi - e, "mid": rng.uniform(0.2, 2.9)}[family] * rng.choice([-1, 1])
        r1 = u; r2 = p * (math.cos(th) * u + math.sin(th) * w)
        if rng.random() < 0.5:
            r1, r2 = r2, r1
    c = np.linalg.norm(r2 - r1); s = (np.linalg.norm(r1) + np.linalg.norm(r2) + c) / 2
    M = int(rng.choice([0, 0, 1, 3])); br = "short" if M and rng.random() < 0.5 else "long"
    T = 10 ** rng.uniform(-1.5, 1.3) if M == 0 else (M * math.pi + 2) * rng.uniform(1.3, 4)
    if family == "short" and M == 0 and rng.random() < 0.5:
        T *= c / s
    return [float(v) for v in r1] + [float(v) for v in r2] + [float(T * math.sqrt(s**3 / 2))], M, br


GROUPS = ([("0", r) for r in (1.3, 10, 1e2, 1e3, 1e4, 1e6, 1e9, 1e12, 1e18)] + [("180", r) for r in (1.3, 10, 1e2, 1e3, 1e4, 1e6, 1e9, 1e12, 1e18)]
          + [("mid", r) for r in (1.0, 1e3, 1e9)] + [("short", c) for c in (4e-2, 1e-2, 1e-3, 1e-5, 1e-7, 1e-9)])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=40); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--hessian", action="store_true"); ap.add_argument("--write-tests", action="store_true")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    n = 2 if a.write_tests else a.n
    cs = [(g, draw(*g, rng)) for g in GROUPS for _ in range(n)]
    with Pool(max(1, (os.cpu_count() or 2) - 2)) as P:
        refs = P.map(reference, [(*c, a.hessian) for _, c in cs], chunksize=4)
    if a.write_tests:
        out = os.path.join(os.path.dirname(__file__), "..", "tests", "data", "sens_extreme.csv")
        with open(out, "w") as f:
            f.write("# family,parameter,M,branch,r1,r2,tof,v1,v2,J (6x7 by rows); mu = 1; validation/sens_extreme.py --write-tests\n")
            for (g, (y, M, br)), r in zip(cs, refs):
                if r is not None:
                    f.write(",".join([g[0], repr(g[1]), str(M), "-1" if br == "short" else "1"]
                                     + ["%.17g" % v for v in (*y, *r[0], *r[1].ravel())]) + "\n")
        return
    B, O, nrm = (slice(0, 3), slice(3, 6), slice(6, 7)), (slice(0, 3), slice(3, 6)), np.linalg.norm
    rows = {}
    for (g, (y, M, br)), r in zip(cs, refs):
        if r is None:
            continue
        o = geelam.sensitivities(y[:3], y[3:6], y[6], M=M, branch=br, order=2 if a.hessian else 1)
        v, J = np.concatenate(o[:2]), o[2]
        ev = max(nrm(v[q] - r[0][q]) / nrm(r[0][q]) for q in O)
        eJ = max(nrm(J[q][:, b] - r[1][q][:, b]) / nrm(r[1][q][:, b]) for q in O for b in B)
        eH = abs(o[3] - r[2]).max() / abs(r[2]).max() if a.hessian else math.nan
        rows.setdefault(g, []).append((ev, ev / geelam.error_estimate(y[:3], y[3:6], y[6], o[0], o[1], J), eJ, eH))
    print("transfers near 0 and 180 deg (1e-7 to 0.05 rad away), by ratio of the radii; short: by chord length.\nmedian / largest relative error\n")
    print("| angle | ratio or chord | n | velocities | largest, of its estimate | Jacobian, worst block |" + (" Hessian, whole |" if a.hessian else ""))
    print("|---|---|---|---|---|---|" + ("---|" if a.hessian else ""))
    skipped = sum(r is None for r in refs)
    for g, e in rows.items():
        e = np.array(e); f = lambda i: "%.1e / %.1e" % (np.median(e[:, i]), e[:, i].max())
        print(f"| {g[0]} | {g[1]:g} | {len(e)} | {f(0)} | {e[:, 1].max():.2f} | {f(2)} |" + (f" {f(3)} |" if a.hessian else ""))
    print(f"\n{len(cs)} problems drawn, {skipped} without a solution or a converged reference")


if __name__ == "__main__":
    main()
