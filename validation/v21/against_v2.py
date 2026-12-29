# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""The direct solver of 2.1 against the iterative one of 2.0 on many random problems, ordinary and extreme.

Both libraries solve the same batches. A row counts as suspect when the statuses differ, or when the velocities differ by more
than 1e-12 and by more than 20 times the change caused by moving the inputs by one unit in the last place (measured with the 2.0
library). Close to the minimum time of M >= 1 revolutions a changed status can be rounding, so those rows are tried again with
tof moved by +-2 units in the last place, and pass if the statuses then agree.

Usage: python validation/v21/against_v2.py <2.1 library> <2.0 library> [seconds, default 50] [seed]
"""
import ctypes
import sys
import time

import numpy as np

D, I = ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int)


def library(path):
    f = ctypes.CDLL(path).glam_solve_batch
    f.argtypes = [ctypes.c_int, D, D, D, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, D, D, I, ctypes.c_int]

    def solve(r1, r2, t, cw, M, br):
        n = len(t); v = np.full((n, 6), np.nan); a, b = np.empty((n, 3)), np.empty((n, 3)); s = np.empty(n, np.intc)
        r1, r2, t = (np.ascontiguousarray(x) for x in (r1, r2, t))
        f(n, *(x.ctypes.data_as(D) for x in (r1, r2, t)), 1.0, cw, M, br, a.ctypes.data_as(D), b.ctypes.data_as(D), s.ctypes.data_as(I), 4)
        ok = s == 0
        v[ok, :3], v[ok, 3:] = a[ok], b[ok]
        return v, s
    return solve


def error(a, b):
    with np.errstate(all="ignore"):
        return np.maximum(*(np.linalg.norm(a[:, k] - b[:, k], axis=1) / np.linalg.norm(b[:, k], axis=1) for k in (slice(0, 3), slice(3, 6))))


def problems(g, n):
    kind = g.integers(0, 6)
    u = g.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    w = np.cross(u, g.normal(size=(n, 3))); w /= np.linalg.norm(w, axis=1)[:, None]
    th = g.uniform(0, 2 * np.pi, n); lr = g.uniform(-1, 1, n)
    small = g.choice([-1, 1], n) * 10 ** g.uniform(-14, 0, n)
    if kind == 1: th = small
    elif kind == 2: th = np.pi + small
    elif kind == 3: lr = g.uniform(-8, 8, n)
    elif kind == 4: th, lr = small, g.choice([-1, 1], n) * 10 ** g.uniform(-14, 0, n)  # nearly coincident endpoints
    elif kind == 5: th, lr = np.where(g.random(n) < .5, 0, np.pi) + small, g.uniform(-8, 8, n)
    r2 = (10 ** lr)[:, None] * (np.cos(th)[:, None] * u + np.sin(th)[:, None] * w)
    c = np.linalg.norm(r2 - u, axis=1); s = (1 + 10 ** lr + c) / 2
    unit = np.sqrt(s ** 3 / 2)
    M = int(g.choice([0, 0, 0, 1, 2, 3, 4, 7, 30, 500, 40000]))
    if M == 0:
        t = 10 ** (g.uniform(-2, 3, n) if g.random() < .6 else g.uniform(-12, 12, n))
    else:  # around and above the minimum time, which lies between M pi and (M + 1) pi
        t = M * np.pi + np.pi * 10 ** g.uniform(-3, 1, n) if g.random() < .6 else (M + 1) * np.pi * 10 ** g.uniform(0, 8, n)
    f = 10 ** (g.uniform(-3, 3) if g.random() < .5 else 0)  # units
    return u * f, r2 * f, t * unit * f ** 1.5, int(g.integers(0, 2)), M, int(g.choice([-1, 1])), kind


def main():
    new, old = library(sys.argv[1]), library(sys.argv[2])
    limit = float(sys.argv[3]) if len(sys.argv) > 3 else 50
    g = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 20261229)
    start, total, solved, suspects, worst, rounding = time.time(), 0, 0, 0, 0.0, 0
    n = 50000
    while time.time() - start < limit:
        r1, r2, t, cw, M, br, kind = problems(g, n)
        (a, s), (b, q) = new(r1, r2, t, cw, M, br), old(r1, r2, t, cw, M, br)
        total += n; solved += int((s == 0).sum())
        e = error(a, b)
        look = (s != q) | ((s == 0) & ~(e <= 1e-12))
        if not look.any():
            worst = max(worst, float(np.nanmax(e, initial=0))); continue
        i = np.where(look)[0]
        x, y, z = r1[i], r2[i], t[i]
        k = np.zeros(len(i)); near = np.zeros(len(i), bool)
        for step in range(8):
            p, r, w = (np.nextafter(v, v + np.where(g.random(v.shape) < .5, -1, 1) * (np.abs(v) + 1e-300)) for v in (x, y, z))
            c, cs = old(p, r, w, cw, M, br)
            k = np.fmax(k, error(c, b[i])); near |= cs == s[i]
        for f in (-8, 8):  # a single unit in the last place can vanish in the solver's own rounding of the time
            k = np.fmax(k, error(old(x, y, z * (1 + f * 2.22e-16), cw, M, br)[0], b[i]) / 8)
        if M:
            for f in (-2, 2):
                near |= old(x, y, z * (1 + f * 2.22e-16), cw, M, br)[1] == s[i]
        ok = np.where(s[i] != q[i], near, e[i] <= 20 * k)
        rounding += int((ok & (s[i] != q[i])).sum())
        for j in np.where(~ok)[0][:3]:
            print(f"suspect: kind {kind} M {M} branch {br} cw {cw} status {s[i][j]} / {q[i][j]} difference {e[i][j]:.1e} rounding {k[j]:.1e} "
                  f"r1 {x[j].tolist()} r2 {y[j].tolist()} tof {float(z[j])!r}", flush=True)
        suspects += int((~ok).sum())
    print(f"{total} problems, {solved} solved, {suspects} suspects, {rounding} statuses that differ within rounding of the minimum time")
    return suspects != 0


sys.exit(main())
