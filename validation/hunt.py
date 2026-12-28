# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""Targeted search for g-lam defects where they are most likely: the hand-picked thresholds,
combinations of hard features, retrograde transfers, and an adversarial search.

Every problem is a double-precision Lambert problem (r1, r2, tof, mu = 1, M) whose exact solution
is computed from scratch at 50 digits by the universal-variable reference of geelam.validate
(uv_roots: Stumpff functions, bracketed root finding, golden-section minimum for M >= 1). That
reference shares no code or formulation with g-lam. Problems are *placed* with Lancaster's
time-of-flight equation T(x; lambda, M) at 90 digits, which only decides where a problem lands;
the grading never uses it.

Grading, as in geelam.validate: relative velocity error err (worse of v1 and v2, worse of both
branches for M >= 1) against the reference, and the conditioning floor kappa (largest relative
change of the exact solution when one input double moves by one ulp).
  fail:        unsolved, or err > max(1e-8, 10 kappa)                  (a claimed-bug)
  digit loss:  err / max(kappa, eps) > 100 and err > 1e-14            (worse than any published run)

Parts (all with fresh seeds, random orientation, so about half of all problems are retrograde
about +z and solved with retrograde=True):
  thresholds  both sides of every hand-picked threshold in the solver (offsets 1e-13 .. 1e-1)
  combos      hard features together: near 0/180/360 deg, radius ratios 1e+-6, M up to 1e7,
              tof near the multi-revolution minimum, extreme tof
  thresholds2 the same for the 2.0 core: table edges, series switches, double-double zone, 1-lane fallbacks
  exist       tof within 1e-15 .. 1e-6 of the multi-revolution minimum, both sides: is existence right?
  retro       the five constructed families of geelam.validate without the prograde mirroring
  adversarial chains that move a problem towards larger err/kappa (local random search)

Since 2.0 every problem is also solved in a batch of 5 (must give the same bits as the single call: class
"bits") and its error is compared with error_estimate (class "estimate" if larger).

Usage: python validation/hunt.py --out DIR [--n-thresh 400 --n-combo 20000 --n-retro 4000
       --adv-minutes 20 --workers 8 --seed 20261129]
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import signal
import sys
import time
from multiprocessing import Pool

import numpy as np
import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from geelam import validate as V  # noqa: E402
import geelam  # noqa: E402

EPS = 2.220446049250313e-16
PI = math.pi
CASE_TIMEOUT = 60  # seconds for one problem (reference + conditioning), else counted as timeout


PAUSE_FILE = os.environ.get("HUNT_PAUSE_FILE")  # while this file exists, no new problem is started
paused = 0.0  # seconds this process has spent waiting for it


class Timeout(Exception):
    pass


def wait_if_paused():
    global paused
    while PAUSE_FILE and os.path.exists(PAUSE_FILE):
        time.sleep(1.0)
        paused += 1.0


def _alarm(signum, frame):
    raise Timeout()


# ------------------------------------------------------------------------------ placement (90 digits)

def lancaster_T(x, lam, M):
    """Lancaster's non-dimensional time of flight (placement only)."""
    x = mp.mpf(x)
    E = x * x - 1
    y = mp.sqrt(1 + lam * lam * E)
    if x < 1:
        psi = mp.acos(max(-1, min(1, x * y - lam * E)))
        return ((psi + M * mp.pi) / mp.sqrt(-E) - x + lam * y) / (-E)
    if x == 1:
        return mp.mpf(2) / 3 * (1 - lam ** 3)
    psi = mp.acosh(x * y - lam * E)
    return (psi / mp.sqrt(E) - x + lam * y) / (-E)


def lancaster_Tmin(lam, M):
    a, b = mp.mpf(-1) + mp.mpf(10) ** -40, mp.mpf(1) - mp.mpf(10) ** -40
    g = (mp.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = lancaster_T(c, lam, M), lancaster_T(d, lam, M)
    for _ in range(220):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a); fc = lancaster_T(c, lam, M)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a); fd = lancaster_T(d, lam, M)
    return min(fc, fd)


def solve_x(f, target, lo, hi, rng, n=240):
    """A root of f(x) = target in (lo, hi), chosen at random among the sign changes on a grid."""
    xs = [lo + (hi - lo) * mp.mpf(i) / n for i in range(1, n)]
    fs = [f(x) - target for x in xs]
    ch = [i for i in range(len(xs) - 1) if fs[i] * fs[i + 1] < 0]
    if not ch:
        return None
    i = ch[int(rng.integers(len(ch)))]
    a, b, fa = xs[i], xs[i + 1], fs[i]
    for _ in range(200):
        m = (a + b) / 2
        fm = f(m) - target
        if fm * fa > 0:
            a, fa = m, fm
        else:
            b = m
    return (a + b) / 2


def rotation(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def geometry(R1, R2, theta, rng):
    """r1, r2 (doubles) at transfer angle theta in (0, 2 pi) measured in the direction of motion,
    randomly oriented. Returns r1, r2, retro (motion clockwise about +z), long_way; or None when
    rounding moved the transfer angle across 0, pi or 2 pi (as seen by g-lam)."""
    Q = rotation(rng)
    p1 = [mp.mpf(R1), 0, 0]
    p2 = [mp.mpf(R2) * mp.cos(theta), mp.mpf(R2) * mp.sin(theta), 0]
    r1 = [float(sum(mp.mpf(Q[i][j]) * p1[j] for j in range(3))) for i in range(3)]
    r2 = [float(sum(mp.mpf(Q[i][j]) * p2[j] for j in range(3))) for i in range(3)]
    retro = Q[2][2] < 0
    long_way = theta > mp.pi
    hz = r1[0] * r2[1] - r1[1] * r2[0]
    if hz == 0 or ((hz < 0) != retro) != long_way:
        return None
    # the rounded problem must still turn the same way about the motion normal
    n = Q[:, 2]
    h = np.cross(r1, r2)
    if np.dot(h, n) == 0 or ((np.dot(h, n) < 0) != long_way):
        return None
    return r1, r2, bool(retro), bool(long_way)


def lam_of(r1, r2, long_way):
    a = [mp.mpf(v) for v in r1]; b = [mp.mpf(v) for v in r2]
    R1 = mp.sqrt(sum(v * v for v in a)); R2 = mp.sqrt(sum(v * v for v in b))
    c = mp.sqrt(sum((u - v) ** 2 for u, v in zip(a, b)))
    s = (R1 + R2 + c) / 2
    lam = (-1 if long_way else 1) * mp.sqrt(1 - c / s)
    return lam, s, R1, R2, c


def theta_for_sigma2(R1, R2, sig2, long_way):
    """Transfer angle giving c/s = sig2 for radii R1, R2 (None if impossible)."""
    R1, R2, sig2 = mp.mpf(R1), mp.mpf(R2), mp.mpf(sig2)
    c = sig2 * (R1 + R2) / (2 - sig2)
    ct = (R1 * R1 + R2 * R2 - c * c) / (2 * R1 * R2)
    if not (-1 < ct < 1):
        return None
    th = mp.acos(ct)
    return 2 * mp.pi - th if long_way else th


# ------------------------------------------------------------------------------ one problem

def run_glam(r1, r2, tof, M, retro, refs):
    """Solves with g-lam: (err, status, bits differ single/batch, largest err / error_estimate)."""
    err, ratio, bits = 0.0, 0.0, False
    B1, B2, BT = np.tile(r1, (5, 1)), np.tile(r2, (5, 1)), np.full(5, tof)
    for k, br in enumerate(["long"] if M == 0 else ["short", "long"]):
        try:
            v1, v2 = geelam.solve(r1, r2, tof, M=M, branch=br, retrograde=retro)
        except Exception as ex:  # noqa: BLE001
            return math.inf, type(ex).__name__, bits, ratio
        b1, b2, _ = geelam.solve(B1, B2, BT, M=M, branch=br, retrograde=retro)
        bits |= not (np.all(b1 == np.asarray(v1)) and np.all(b2 == np.asarray(v2)))
        ref = refs[k]
        e = max(math.dist(v1, ref[:3]) / math.hypot(*ref[:3]), math.dist(v2, ref[3:]) / math.hypot(*ref[3:]))
        err = max(err, e)
        try:
            s = geelam.sensitivities(r1, r2, tof, M=M, branch=br, retrograde=retro)
            est = float(geelam.error_estimate(r1, r2, tof, s[0], s[1], s[2]))
        except geelam.GlamError:
            # the derivatives overflow outside 1e-76 < T < 1e24 (docs/limitations.md); inside, an error here is a defect
            s = (math.hypot(*r1) + math.hypot(*r2) + math.dist(r1, r2)) / 2
            est = 0.0 if 1e-76 < tof * math.sqrt(2 / s ** 3) < 1e24 else math.nan
        if est == 0:
            ratio = math.inf
        elif est == est:
            ratio = max(ratio, e / est)
    return err, "ok", bits, ratio


def make(spec, seed, idx):
    """spec: dict describing where to place the problem. Returns a result dict or None (skipped)."""
    rng = np.random.default_rng([seed, idx])
    mp.mp.dps = 90
    R1 = 10 ** rng.uniform(-1, 1)
    g = spec.get
    # geometry
    if g("sig2") is not None:  # target lambda through c/s
        sig2 = g("sig2"); lw = g("long_way")
        R2 = R1 * 10 ** rng.uniform(-1, 1)
        th = theta_for_sigma2(R1, R2, sig2, lw)
        if th is None:
            R2 = R1 * (1 + (1 if rng.random() < 0.5 else -1) * 0.9 * rng.random() * sig2)
            th = theta_for_sigma2(R1, R2, sig2, lw)
            if th is None:
                return None
    elif g("rho") is not None:  # target (R1 - R2)/c through the radius ratio
        t = g("rho"); th = mp.mpf(g("theta"))
        A = 1 - t * t; B = -2 * (1 - t * t * mp.cos(th))
        disc = B * B - 4 * A * A
        if disc < 0:
            return None
        roots = [(-B + sg * mp.sqrt(disc)) / (2 * A) for sg in (1, -1)]
        roots = [r for r in roots if r > 0 and ((1 - r) > 0) == (t > 0)]
        if not roots:
            return None
        R2 = R1 * float(roots[int(rng.integers(len(roots)))])
    else:
        R2 = R1 * g("ratio")
        th = mp.mpf(g("theta"))
    if g("rho") is not None:
        th = mp.mpf(g("theta"))
    if not (0 < th < 2 * mp.pi):
        return None
    geo = geometry(R1, R2, th, rng)
    if geo is None:
        return None
    r1, r2, retro, long_way = geo
    lam, s, _, _, _ = lam_of(r1, r2, long_way)
    M = int(g("M", 0))
    # time of flight
    mode, val = g("T")
    if mode == "T1":
        T = mp.mpf(2) / 3 * (1 - lam ** 3) * mp.mpf(val)
    elif mode == "abs":
        T = mp.mpf(val)
    elif mode == "x":
        T = lancaster_T(mp.mpf(val), lam, 0)
    elif mode == "u":  # u = -E eta^2 with E = x^2 - 1, eta = y - lambda x
        def fu(x):
            E = x * x - 1; y = mp.sqrt(1 + lam * lam * E)
            return -E * (y - lam * x) ** 2
        x = solve_x(fu, mp.mpf(val), mp.mpf(-1) + mp.mpf(10) ** -30, mp.mpf(1) - mp.mpf(10) ** -30, rng) if val > 0 \
            else solve_x(fu, mp.mpf(val), mp.mpf(1) + mp.mpf(10) ** -30, mp.mpf(50), rng)
        if x is None:
            return None
        T = lancaster_T(x, lam, 0)
    elif mode == "cpsi":
        def fc(x):
            E = x * x - 1; y = mp.sqrt(1 + lam * lam * E)
            return x * y - lam * E
        x = solve_x(fc, mp.mpf(val), mp.mpf(-1) + mp.mpf(10) ** -30, mp.mpf(1) - mp.mpf(10) ** -30, rng) if val <= 1 \
            else solve_x(fc, mp.mpf(val), mp.mpf(1) + mp.mpf(10) ** -30, mp.mpf(50), rng)
        if x is None:
            return None
        T = lancaster_T(x, lam, 0)
    elif mode == "tmin":
        T = lancaster_Tmin(lam, M) * (1 + mp.mpf(val))
    else:
        raise ValueError(mode)
    tof = float(T / (mp.sqrt(2 / s) / s))
    if not (tof > 0 and math.isfinite(tof)):
        return None
    mp.mp.dps = V.DPS
    zs, _, uv = V.uv_roots(r1, r2, tof, 1.0, M, long_way=long_way)
    if g("exist"):
        try:
            geelam.solve(r1, r2, tof, M=M, retrograde=retro)
            got = 2
        except geelam.NoSolutionError:
            got = 0
        except geelam.GlamError as ex:
            got = type(ex).__name__
        if got != len(zs):
            return dict(part=spec["part"], label=spec["label"], M=M, retro=retro, long_way=long_way, lam=float(lam),
                        sigma=float(mp.sqrt(1 - lam * lam)), err=math.inf, kappa=0.0, bits=False, est=0.0,
                        status=f"existence: g-lam {got}, reference {len(zs)}", r1=r1, r2=r2, tof=tof)
        if not zs:
            return dict(part=spec["part"], label=spec["label"], M=M, retro=retro, long_way=long_way, lam=float(lam),
                        sigma=float(mp.sqrt(1 - lam * lam)), err=0.0, kappa=EPS, bits=False, est=0.0, status="ok",
                        r1=r1, r2=r2, tof=tof)
    if (M == 0 and len(zs) != 1) or (M > 0 and len(zs) != 2):
        return None
    refs = []
    for z in zs:
        v1, v2 = uv.velocities(z)
        refs.append([float(v) for v in v1 + v2])
    kappa = V.conditioning(r1, r2, tof, long_way, M, zs, refs)
    err, status, bits, est = run_glam(r1, r2, tof, M, retro, refs)
    return dict(part=spec["part"], label=spec["label"], M=M, retro=retro, long_way=long_way,
                lam=float(lam), sigma=float(mp.sqrt(1 - lam * lam)), err=err, kappa=kappa, status=status,
                bits=bits, est=est, r1=r1, r2=r2, tof=tof)


def run_one(args):
    spec, seed, idx = args
    wait_if_paused()
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(CASE_TIMEOUT)
    dps = V.DPS
    try:
        res = make(spec, seed, idx)
        if res is not None and (classify(res) not in ("ok", "refused") or res["est"] > 0.5):
            # 50 digits are not always enough for the reference (roots within 1e-25 of a pole of its
            # time function, extremely short flights): grade every suspected failure, and every error above
            # half its estimate, again with more
            V.DPS = 600 if spec["T"][0] == "abs" and spec["T"][1] < 1e-30 else 150
            signal.alarm(4 * CASE_TIMEOUT)
            again = make(spec, seed, idx)
            if again is not None:
                again["regraded"] = classify(again) == "ok"
                res = again
        return res
    except Timeout:
        return dict(part=spec["part"], label=spec["label"], timeout=True)
    except (RuntimeError, ZeroDivisionError, ValueError, OverflowError):
        return None
    finally:
        V.DPS = dps
        signal.alarm(0)


# ------------------------------------------------------------------------------ problem specs

def signed_offsets(rng, n):
    """n relative offsets s * 10^U(-13, -1), both signs, plus a few exact hits."""
    out = [0.0] * max(1, n // 40)
    while len(out) < n:
        out.append((1 if rng.random() < 0.5 else -1) * 10 ** rng.uniform(-13, -1))
    return out


def random_time(rng, M):
    if M == 0:
        return ("T1", 10 ** rng.uniform(-4, 4))
    return ("tmin", 10 ** rng.uniform(-8, 1))


def random_M(rng):
    return 0 if rng.random() < 0.7 else int(10 ** rng.uniform(0, 4))


def free_theta(rng):
    while True:
        th = 2 * PI * rng.random()
        if min(th, abs(th - PI), 2 * PI - th) > 1e-3:
            return th


def threshold_specs(n, rng):
    specs = []
    # --- geometry thresholds, through sigma^2 = c/s = 1 - lambda^2 (both transfer directions)
    sig_edges = [0.01, 0.03, 0.05, 0.08, 0.12, 0.2, 0.3, 0.45]          # zero-rev table, fast path, mrev cells
    lam_edges = [0.8, 0.4, 0.99] + [math.sin(2 * math.atan(t)) for t in (0.375, 0.25, 0.125)]  # |lambda| switch, t cells
    for name, sig in [(f"sigma={v:g}", v) for v in sig_edges] + [(f"|lambda|={v:.4g}", math.sqrt(1 - v * v)) for v in lam_edges]:
        for d in signed_offsets(rng, n):
            sg = sig * (1 + d)
            M = random_M(rng)
            specs.append(dict(part="thresholds", label=name, sig2=sg * sg, long_way=rng.random() < 0.5,
                              M=M, T=random_time(rng, M)))
    # lambda = 0 (transfer angle near 180 deg)
    for d in signed_offsets(rng, n):
        lw = d < 0
        lam = abs(d) * 0.5
        M = random_M(rng)
        specs.append(dict(part="thresholds", label="lambda=0", sig2=1 - lam * lam, long_way=lw, M=M,
                          T=random_time(rng, M)))
    # velocity reconstruction switch rho = (R1 - R2)/c = +-0.5
    for t in (0.5, -0.5):
        for d in signed_offsets(rng, n):
            M = random_M(rng)
            specs.append(dict(part="thresholds", label=f"rho={t:+g}", rho=t * (1 + d), theta=free_theta(rng), M=M,
                              T=random_time(rng, M)))
    # --- zero-rev time thresholds
    def geo():
        return dict(ratio=10 ** rng.uniform(-1.5, 1.5), theta=free_theta(rng))
    for v in (1e-3, 0.05, 0.2, 0.5, 1.0, 0.75 ** -3, 0.45 ** -3, 125.0, 8000.0, 1e12):
        for d in signed_offsets(rng, n):
            specs.append(dict(part="thresholds", label=f"T/T1={v:g}", T=("T1", v * (1 + d)), **geo()))
    for v in (5e-7, 1e-6, 1e-3):       # |x - 1|: near-parabolic switch, edge tolerance, Newton correction
        for d in signed_offsets(rng, n):
            sgn = 1 if rng.random() < 0.5 else -1
            specs.append(dict(part="thresholds", label=f"|x-1|={v:g}", T=("x", 1 + sgn * v * (1 + d)), **geo()))
    for v in (0.02, 0.1, 0.35):        # |u|: series variants and series cut
        for d in signed_offsets(rng, n):
            sgn = 1 if rng.random() < 0.5 else -1
            specs.append(dict(part="thresholds", label=f"|u|={v:g}", T=("u", sgn * v * (1 + d)), **geo()))
    for v in (0.6, -0.7):              # cos psi: asin / acos / pi - asin
        for d in signed_offsets(rng, n):
            specs.append(dict(part="thresholds", label=f"cospsi={v:g}", T=("cpsi", v * (1 + d)), **geo()))
    # --- multi-revolution thresholds
    for d in signed_offsets(rng, n):   # near-minimum zone
        M = int(10 ** rng.uniform(0, 4))
        specs.append(dict(part="thresholds", label="T/Tmin-1=2.5e-3", M=M, T=("tmin", 2.5e-3 * (1 + d)), **geo()))
    for Mc in (2, 5, 20, 10 ** 6, 10 ** 7):  # 1/M cell edges and table ends
        for i in range(n):
            M = max(1, Mc + int(rng.integers(-1, 2)))
            specs.append(dict(part="thresholds", label=f"M~{Mc:g}", M=M, T=random_time(rng, M), **geo()))
    return specs


def threshold2_specs(n, rng):
    """Switch points of the 2.0 core (kernel.hpp, guess.hpp, nearmin.hpp)."""
    specs = []
    def geo():
        return dict(ratio=10 ** rng.uniform(-1.5, 1.5), theta=free_theta(rng))
    def add(label, **k):
        specs.append(dict(part="thresholds2", label=label, **k))
    for i in range(8 * n):              # rows of the guess table: T a power of two, incl. both ends
        e = int(rng.integers(-13, 43))
        add("T=2^e", T=("abs", 2.0 ** e * (1 + signed_offsets(rng, 2)[1])), **geo())
    for v in (2.0 ** -12, 2.0 ** 41, 2.0 ** -100, 2.0 ** 100, 2.0 ** -200, 2.0 ** 200):   # ends of the table and of the kernel
        for d in signed_offsets(rng, n):
            add(f"T={v:.3g}", T=("abs", v * (1 + d)), **geo())
    for i in range(4 * n):              # any representable T
        add("T any", T=("abs", 10 ** rng.uniform(-90, 90)), **geo())
    for i in range(8 * n):              # columns: sigma^2 = k / 32, both directions
        k = int(rng.integers(1, 32)); d = signed_offsets(rng, 2)[1]
        add("sigma^2=k/32", sig2=min(k / 32 * (1 + d), 1 - 1e-15), long_way=rng.random() < 0.5, M=0,
            T=("abs", 2.0 ** rng.uniform(-12, 12)))
    for i in range(8 * n):              # lambda -> -1 with T in 2..4: cells above tolerance (kink at x = 0)
        add("kink x=0", sig2=10 ** rng.uniform(-12, -1), long_way=True, M=0, T=("abs", 2.0 ** rng.uniform(0.8, 2.3)))
    for i in range(4 * n):              # nearly coincident, short way, any T
        add("sigma->0", sig2=10 ** rng.uniform(-14, -2), long_way=False, M=0, T=("abs", 2.0 ** rng.uniform(-30, 45)))
    for v in (0.02, 1e-4, 1e-5):        # |1 - x^2|: near-parabolic formulas
        for d in signed_offsets(rng, n):
            sgn = 1 if rng.random() < 0.5 else -1
            add(f"|1-x^2|={v:g}", T=("x", math.sqrt(1 + sgn * v * (1 + d))), **geo())
            add(f"|1-x^2|={v:g} s~0", sig2=10 ** rng.uniform(-10, -3), long_way=rng.random() < 0.5,
                T=("x", math.sqrt(1 + sgn * v * (1 + d))))
    for v in (0.3, -0.3):               # |z| = sin^2(psi/2): series switch
        for d in signed_offsets(rng, n):
            add(f"z={v:g}", T=("cpsi", 1 - 2 * v * (1 + d)), **geo())
    for d in signed_offsets(rng, n):    # cos psi = 0
        add("cospsi=0", T=("cpsi", d), **geo())
    for d in signed_offsets(rng, n):    # x = 0
        add("x=0", T=("x", d), **geo())
    for v in (1e-6, 9e-4, 2.5e-3):      # double-double zone; series start v = sqrt(1 - Tmin/T) = 0.03
        for d in signed_offsets(rng, 2 * n):
            add(f"T/Tmin-1={v:g}", M=int(10 ** rng.uniform(0, 5)), T=("tmin", v * (1 + d)), **geo())
            add(f"T/Tmin-1={v:g} s~0", M=int(10 ** rng.uniform(0, 5)), T=("tmin", v * (1 + d)),
                sig2=10 ** rng.uniform(-10, -2), long_way=rng.random() < 0.5)
    return specs


def exist_specs(n, rng):
    specs = []
    for i in range(12 * n):
        d = (1 if rng.random() < 0.5 else -1) * 10 ** rng.uniform(-15.5, -6)
        g = dict(ratio=10 ** rng.uniform(-2, 2), theta=free_theta(rng)) if i % 2 else \
            dict(sig2=10 ** rng.uniform(-10, -1), long_way=rng.random() < 0.5)
        specs.append(dict(part="exist", label=f"exist {'above' if d > 0 else 'below'} {'s~0' if i % 2 == 0 else 'free'}",
                          M=int(10 ** rng.uniform(0, 6)), T=("tmin", d), exist=True, **g))
    return specs


def combo_specs(n, rng):
    specs = []
    for i in range(n):
        u = rng.random()
        if u < 0.5:                                    # near 0, 180 or 360 deg
            base = [0.0, PI, 2 * PI][int(rng.integers(3))]
            d = 10 ** rng.uniform(-12, -3)
            th = base + (d if base == 0 else -d if base == 2 * PI else (d if rng.random() < 0.5 else -d))
            tag = ["0", "180", "360"][int(round(base / PI))]
        else:
            th, tag = free_theta(rng), "free"
        v = rng.random()
        if v < 0.4:
            ratio, rt = 10 ** rng.uniform(-6, 6), "ratio1e6"
        elif v < 0.6:
            ratio, rt = 1 + (1 if rng.random() < 0.5 else -1) * 10 ** rng.uniform(-12, -2), "ratio~1"
        else:
            ratio, rt = 10 ** rng.uniform(-0.7, 0.7), "ratio"
        if rng.random() < 0.4:
            M = 0
            w = rng.random()
            T = ("T1", 10 ** rng.uniform(-9, 18)) if w < 0.6 else ("x", 1 + (1 if rng.random() < 0.5 else -1) * 10 ** rng.uniform(-10, -1))
            tt = "extremeT" if w < 0.6 else "nearpar"
        else:
            M = int(10 ** rng.uniform(0, 7))
            w = rng.random()
            T = ("tmin", 10 ** rng.uniform(-14, -6)) if w < 0.5 else ("tmin", 10 ** rng.uniform(-6, 4))
            tt = "nearTmin" if w < 0.5 else "mrevT"
        specs.append(dict(part="combos", label=f"{tag}/{rt}/{tt}/{'M0' if M == 0 else 'M1+'}", ratio=ratio, theta=th,
                          M=M, T=T))
    return specs


# ------------------------------------------------------------------------------ retrograde families

def run_retro(args):
    """geelam.validate's constructed families without the prograde mirroring: solved with
    retrograde=True whenever the orbit is clockwise about +z."""
    family, seed, i = args
    wait_if_paused()
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(CASE_TIMEOUT)
    try:
        rng = np.random.default_rng([seed, i])
        mp.mp.dps = V.DPS
        p = V.draw(family, rng)
        r1, r2, tof, z0, long_way = V.construct(p["e"], p["q"], p["inc"], p["raan"], p["argp"], p["nu1"], p["dnu"], p["M"])
        retro = math.cos(p["inc"]) < 0
        r1d = [float(x) for x in r1]; r2d = [float(x) for x in r2]; tofd = float(tof)
        hz = r1d[0] * r2d[1] - r1d[1] * r2d[0]
        if hz == 0 or ((hz < 0) != retro) != bool(long_way):
            return None
        sols, zs = V.reference(r1d, r2d, tofd, 1.0, long_way, p["M"], z0)
        refs = [[float(x) for x in s[0] + s[1]] for s in sols]
        kappa = V.conditioning(r1d, r2d, tofd, long_way, p["M"], zs, refs)
        M = p["M"]
        err, status, bits, est = run_glam(r1d, r2d, tofd, M, retro, refs)
        return dict(part="retro", label=f"{family}/{'retro' if retro else 'pro'}", M=M, retro=retro, long_way=bool(long_way),
                    lam=float("nan"), sigma=float("nan"), err=err, kappa=kappa, status=status, bits=bits, est=est, r1=r1d, r2=r2d, tof=tofd)
    except Timeout:
        return dict(part="retro", label=family, timeout=True)
    except (RuntimeError, ZeroDivisionError, ValueError, OverflowError):
        return None
    finally:
        signal.alarm(0)


# ------------------------------------------------------------------------------ adversarial search

def score(r):
    if r is None or r.get("timeout"):
        return None
    if not math.isfinite(r["err"]):
        return math.inf
    k = r["kappa"]
    if not (k == k) or math.isinf(k):  # existence undetermined / NaN: no information
        return None
    return r["err"] / max(k, EPS)


def adv_spec(p, mrev):
    """p = [log10 ratio, base index (0..2, continuous), sign, log10 offset, log10 M, log10 time parameter]."""
    k = int(min(2, max(0, round(p[1]))))
    base = k * PI
    off = 10 ** min(0.49, p[3])
    if k == 0:
        th = off
    elif k == 2:
        th = 2 * PI - off
    else:
        th = PI + (off if p[2] >= 0 else -off)
    if mrev:
        M = int(round(10 ** min(7.0, max(0.0, p[4]))))
        T = ("tmin", 10 ** min(4.0, max(-14.0, p[5])))
    else:
        M, T = 0, ("T1", 10 ** min(18.0, max(-9.0, p[5])))
    return dict(part="adversarial", label=f"adv/{'M1+' if mrev else 'M0'}", ratio=10 ** min(6.0, max(-6.0, p[0])),
                theta=th, M=M, T=T)


def chain(args):
    cid, seed, deadline, start, mrev = args
    rng = np.random.default_rng([seed, 77, cid])
    lo = np.array([-6, 0, -1, -12, 0, -14 if mrev else -9]); hi = np.array([6, 2, 1, 0.49, 7, 4 if mrev else 18])
    p = np.array(start, dtype=float) if start is not None else lo + (hi - lo) * rng.random(6)
    step = (hi - lo) * 0.15
    case_seed = int(rng.integers(1 << 30))
    best = None
    best_s = -1.0
    out = []
    n = 0
    before = paused
    while time.time() < deadline + paused - before:
        q = p.copy()
        if best is not None:
            m = rng.random(6) < 0.5
            m[int(rng.integers(6))] = True
            q[m] += rng.normal(size=6)[m] * step[m]
            if rng.random() < 0.05:
                q[2] = -q[2]
        q = np.clip(q, lo, hi)
        r = run_one((adv_spec(q, mrev), case_seed, n))
        n += 1
        s = score(r)
        if s is None:
            step *= 0.95
            continue
        if r is not None and not r.get("timeout"):
            r["chain"] = cid
            out.append(r)
        if s >= best_s:
            p, best_s, best = q, s, r
            step = np.minimum(step * 1.3, (hi - lo) * 0.3)
        else:
            step = np.maximum(step * 0.92, (hi - lo) * 1e-4)
        if math.isinf(s):
            break
    return out


# ------------------------------------------------------------------------------ driver

def classify(r):
    if r.get("timeout"):
        return "timeout"
    k = r["kappa"]
    lim = max(1e-8, 10 * (k if k == k else math.inf))
    if r["status"] == "DegenerateGeometryError":
        # r1 x r2 below rounding: the plane is undefined and g-lam documents that it refuses
        a, b = np.array(r["r1"]), np.array(r["r2"])
        if np.linalg.norm(np.cross(a, b)) < 2e-15 * np.linalg.norm(a) * np.linalg.norm(b):
            return "refused"
    if r["status"] != "ok" or not (r["err"] <= lim):
        return "FAIL"
    if r["bits"]:
        return "bits"
    if r["est"] > 1:
        return "estimate"
    if r["err"] / max(k if k == k else math.inf, EPS) > 100 and r["err"] > 1e-14:
        return "digitloss"
    return "ok"


def report(rows, title, lines):
    by = {}
    for r in rows:
        by.setdefault(r["label"], []).append(r)
    lines.append(f"\n## {title}\n")
    lines.append(f"{'label':34s} {'n':>6s} {'retro':>5s} {'max err':>9s} {'max err/k':>9s} {'fail':>4s} {'digitloss':>9s} {'timeout':>7s}")
    for lab in sorted(by):
        rs = by[lab]
        good = [r for r in rs if not r.get("timeout")]
        errs = [r["err"] for r in good]
        rat = [r["err"] / max(r["kappa"], EPS) for r in good if r["kappa"] == r["kappa"] and not math.isinf(r["kappa"])]
        cl = [classify(r) for r in rs]
        lines.append(f"{lab:34s} {len(good):6d} {sum(r.get('retro', False) for r in good):5d} "
                     f"{max(errs) if errs else float('nan'):9.2e} {max(rat) if rat else float('nan'):9.1f} "
                     f"{cl.count('FAIL'):4d} {cl.count('digitloss'):9d} {cl.count('timeout'):7d}")


def pool_map(fn, items, workers, log):
    out = []
    t0 = time.time()
    with Pool(workers) as pool:
        for i, r in enumerate(pool.imap_unordered(fn, items, chunksize=4)):
            if r is not None:
                out.append(r)
            if (i + 1) % 200 == 0:
                log(f"  {i + 1}/{len(items)} ({time.time() - t0:.0f} s)")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-thresh", type=int, default=400, help="problems per threshold")
    ap.add_argument("--n-combo", type=int, default=20000)
    ap.add_argument("--n-retro", type=int, default=4000, help="problems per family")
    ap.add_argument("--adv-minutes", type=float, default=20)
    ap.add_argument("--adv-chains", type=int, default=32)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=20261129)
    ap.add_argument("--parts", default="thresholds,thresholds2,exist,combos,retro,adversarial")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    logf = open(os.path.join(a.out, "hunt.log"), "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S')} {msg}"
        print(line, flush=True)
        logf.write(line + "\n"); logf.flush()

    log(f"g-lam {geelam.__version__} ({geelam._core.__file__ if hasattr(geelam, '_core') else ''}), seed {a.seed}")
    rng = np.random.default_rng(a.seed)
    rows = []
    parts = a.parts.split(",")
    if "thresholds" in parts:
        specs = threshold_specs(a.n_thresh, rng)
        log(f"thresholds: {len(specs)} problems")
        rows += pool_map(run_one, [(s, a.seed + 1, i) for i, s in enumerate(specs)], a.workers, log)
    for name, fn, k in (("thresholds2", threshold2_specs, 11), ("exist", exist_specs, 12)):
        if name in parts:
            specs = fn(a.n_thresh, np.random.default_rng(a.seed + k))
            log(f"{name}: {len(specs)} problems")
            rows += pool_map(run_one, [(s, a.seed + k, i) for i, s in enumerate(specs)], a.workers, log)
    if "combos" in parts:
        specs = combo_specs(a.n_combo, rng)
        log(f"combos: {len(specs)} problems")
        rows += pool_map(run_one, [(s, a.seed + 2, i) for i, s in enumerate(specs)], a.workers, log)
    if "retro" in parts:
        items = [(f, a.seed + 3, i) for f in V.FAMILIES for i in range(a.n_retro)]
        log(f"retro: {len(items)} problems")
        rows += pool_map(run_retro, items, a.workers, log)
    if "adversarial" in parts:
        # start half the chains from the worst problems found so far (by err/kappa), half at random
        log(f"adversarial: {a.adv_chains} chains for {a.adv_minutes} min")
        deadline = time.time() + 60 * a.adv_minutes
        args = [(c, a.seed + 4, deadline, None, c % 2 == 1) for c in range(a.adv_chains)]
        with Pool(a.workers) as pool:
            for out in pool.imap_unordered(chain, args):
                rows += out
        log(f"adversarial: {sum(r['part'] == 'adversarial' for r in rows)} problems evaluated")

    # write
    fields = ["part", "label", "M", "retro", "long_way", "lam", "sigma", "err", "kappa", "status", "class", "tof", "r1", "r2"]
    with open(os.path.join(a.out, "hunt_all.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields)
        for r in rows:
            if r.get("timeout"):
                w.writerow([r["part"], r["label"]] + [""] * 8 + ["timeout", "", "", ""])
                continue
            w.writerow([r["part"], r["label"], r["M"], int(r["retro"]), int(r["long_way"]), f"{r['lam']:.17g}",
                        f"{r['sigma']:.17g}", f"{r['err']:.6e}", f"{r['kappa']:.6e}", r["status"], classify(r),
                        f"{r['tof']:.17g}", " ".join(f"{v:.17g}" for v in r["r1"]), " ".join(f"{v:.17g}" for v in r["r2"])])
    lines = [f"# g-lam defect hunt, seed {a.seed}", "",
             "fail = unsolved or err > max(1e-8, 10 kappa); digitloss = err/kappa > 100 and err > 1e-14"]
    for part in ("thresholds", "thresholds2", "exist", "combos", "retro", "adversarial"):
        pr = [r for r in rows if r["part"] == part]
        if pr:
            report(pr, part, lines)
    tot = [classify(r) for r in rows]
    lines.append(f"\nTOTAL problems {len(rows)}: fail {tot.count('FAIL')}, digitloss {tot.count('digitloss')}, "
                 f"timeout {tot.count('timeout')}, single/batch bits differ {tot.count('bits')}, error above estimate "
                 f"{tot.count('estimate')}, refused as collinear to rounding {tot.count('refused')}, "
                 f"passed only against the 150-digit reference {sum(bool(r.get('regraded')) for r in rows)}, largest error/estimate {max(r.get('est', 0.0) for r in rows):.2f}, retrograde {sum(bool(r.get('retro')) for r in rows)}")
    bad = [r for r in rows if classify(r) in ("FAIL", "bits", "estimate")]
    lines.append(f"\nFailures, bit differences and estimate misses ({len(bad)}, first 40):")
    for r in bad[:40]:
        lines.append(f"  {r['label']} M={r['M']} retro={int(r['retro'])} err={r['err']:.3e} kappa={r['kappa']:.3e} "
                     f"est={r['est']:.2f} {classify(r)} {r['status']} sigma={r['sigma']:.3g}\n    r1={r['r1']} r2={r['r2']} tof={r['tof']!r}")
    worst = sorted([r for r in rows if not r.get("timeout") and r["kappa"] == r["kappa"] and not math.isinf(r["kappa"])],
                   key=lambda r: -r["err"] / max(r["kappa"], EPS))[:15]
    lines.append("\nWorst 15 by err/kappa (inputs with 17 digits):")
    for r in worst:
        lines.append(f"  {r['label']:30s} M={r['M']} retro={int(r['retro'])} err={r['err']:.3e} kappa={r['kappa']:.3e} "
                     f"ratio={r['err'] / max(r['kappa'], EPS):.1f} {r['status']}\n    r1={[float(f'{v:.17g}') for v in r['r1']]} "
                     f"r2={[float(f'{v:.17g}') for v in r['r2']]} tof={r['tof']:.17g}")
    txt = "\n".join(lines)
    with open(os.path.join(a.out, "hunt_summary.txt"), "w") as f:
        f.write(txt + "\n")
    print(txt)
    log("done")


if __name__ == "__main__":
    main()
