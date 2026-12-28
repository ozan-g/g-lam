# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""Independent validation of g-lam on problems constructed from known orbits.

Run ``python -m geelam.validate --help``. Needs ``mpmath`` (``pip install g-lam[validate]``).

Method (shares nothing with g-lam's formulation):

1. **Construction.** Draw an orbit (eccentricity, periapsis, orientation) and two true anomalies;
   compute r1, r2 and the time of flight in closed form from Kepler's equation, M full periods
   added for multi-revolution cases. This direction needs no root finding: it is exact at the
   working precision (50 digits).
2. **Rounding.** r1, r2 and tof are rounded to double precision: that is the problem g-lam gets.
3. **Exact reference for the rounded problem.** Re-solved at 50 digits with the universal-variable
   formulation (z = chi^2 / a, Stumpff functions, Lagrange f and g; Bate, Mueller & White) by a
   bracketed root finder started at the constructed root. For M >= 1 the minimum of t(z) on the
   revolution interval is located by golden-section search, and the second root is bracketed on
   the other side of it, so *both* branches get an exact reference without any input from g-lam.
   Branches are labelled by semi-major axis (short-period = smaller a).
4. **Grading.** Relative velocity error ``max(|v1 - v1ref|/|v1ref|, |v2 - v2ref|/|v2ref|)``.
   g-lam must report a solution for every constructed problem (the solution exists by
   construction).

The functions here are used both by the command line tool and by the large-scale validation
in ``validation/`` (millions of problems).
"""
from __future__ import annotations

import argparse
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

try:
    import mpmath as mp
except ImportError:  # pragma: no cover
    mp = None

DPS = 50

# ------------------------------------------------------------------------------------ Stumpff / UV


def _stumpff(z):
    """C(z) = (1 - cos sqrt z)/z, S(z) = (sqrt z - sin sqrt z)/z^1.5, series for small |z|."""
    if abs(z) < mp.mpf("0.1"):
        C = S = mp.mpf(0)
        tc, ts = mp.mpf(1) / 2, mp.mpf(1) / 6
        k = 0
        eps = mp.mpf(10) ** (-mp.mp.dps - 5)
        while True:
            C += tc
            S += ts
            if abs(tc) < eps:
                break
            tc *= -z / ((2 * k + 3) * (2 * k + 4))
            ts *= -z / ((2 * k + 4) * (2 * k + 5))
            k += 1
        return C, S
    if z > 0:
        q = mp.sqrt(z)
        return 2 * mp.sin(q / 2) ** 2 / z, (q - mp.sin(q)) / (q * z)
    q = mp.sqrt(-z)
    return 2 * mp.sinh(q / 2) ** 2 / (-z), (mp.sinh(q) - q) / (q * (-z))


class UV:
    """Universal-variable Lambert equation for a fixed (double) problem, at DPS digits."""

    def __init__(self, r1, r2, tof, mu, long_way):
        self.r1 = [mp.mpf(x) for x in r1]  # exact for doubles; mpf inputs keep their precision
        self.r2 = [mp.mpf(x) for x in r2]
        self.R1 = mp.sqrt(sum(x * x for x in self.r1))
        self.R2 = mp.sqrt(sum(x * x for x in self.r2))
        dot = sum(a * b for a, b in zip(self.r1, self.r2))
        self.A = (-1 if long_way else 1) * mp.sqrt(self.R1 * self.R2 + dot)
        self.tof = mp.mpf(tof)
        self.mu = mp.mpf(mu)
        self.smu = mp.sqrt(self.mu)

    def y(self, z):
        C, S = _stumpff(z)
        return self.R1 + self.R2 + self.A * (z * S - 1) / mp.sqrt(C), C, S

    def t(self, z):
        """Time of flight as a function of z (+inf where y <= 0)."""
        y, C, S = self.y(z)
        if y <= 0:
            return mp.inf
        chi = mp.sqrt(y / C)
        return (chi ** 3 * S + self.A * mp.sqrt(y)) / self.smu

    def velocities(self, z):
        y, C, S = self.y(z)
        f = 1 - y / self.R1
        g = self.A * mp.sqrt(y / self.mu)
        gd = 1 - y / self.R2
        v1 = [(b - f * a) / g for a, b in zip(self.r1, self.r2)]
        v2 = [(gd * b - a) / g for a, b in zip(self.r1, self.r2)]
        return v1, v2

    def sma(self, z):
        y, C, S = self.y(z)
        return y / (C * z) if z != 0 else mp.inf


def _illinois(F, a, b, fa, fb, tol, maxit=400):
    """Root of F in [a, b] (sign change), Illinois-modified regula falsi with bisection fallback."""
    side = 0
    for _ in range(maxit):
        if fa == fb or not mp.isfinite(fa) or not mp.isfinite(fb):
            c = (a + b) / 2
        else:
            c = (a * fb - b * fa) / (fb - fa)
            if not (min(a, b) < c < max(a, b)):
                c = (a + b) / 2
        fc = F(c)
        if fc == 0 or abs(b - a) <= tol * (1 + abs(c)):
            return c
        if (fc > 0) == (fb > 0):
            b, fb = c, fc
            if side == -1:
                fa /= 2
            side = -1
        else:
            a, fa = c, fc
            if side == 1:
                fb /= 2
            side = 1
    return (a + b) / 2


def _bracket(F, z0, lo, hi, increasing):
    """Expand a bracket around z0 (inside (lo, hi)) for the monotone branch of F."""
    f0 = F(z0)
    if f0 == 0:
        return z0, z0, f0, f0
    step = mp.mpf(10) ** -12 * (abs(z0) + mp.mpf(10) ** -6)
    # the root is to the right if F < 0 on an increasing branch (or F > 0 on a decreasing one)
    right = (f0 < 0) == increasing
    a, fa = z0, f0
    for _ in range(400):
        b = a + step if right else a - step
        if right and b >= hi:
            b = (a + hi) / 2
        if not right and b <= lo:
            b = (a + lo) / 2
        fb = F(b)
        if not mp.isfinite(fb):
            # stepped into the infeasible region (y <= 0, t = +inf) next to the root: shrink the step
            step /= 7
            if step < mp.mpf(10) ** (-mp.mp.dps) * (abs(a) + mp.mpf(10) ** -30):
                break
            continue
        if (fb > 0) != (f0 > 0):
            return (a, b, fa, fb) if right else (b, a, fb, fa)
        a, fa = b, fb
        step *= 10
    raise RuntimeError("could not bracket the root")


def _golden_min(F, a, b, tol):
    g = (mp.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = F(c), F(d)
    while abs(b - a) > tol * (1 + abs(a)):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = F(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = F(d)
    return (a + b) / 2


# ------------------------------------------------------------------------------------ construction


def _rot(inc, raan, argp):
    cO, sO, ci, si, cw, sw = mp.cos(raan), mp.sin(raan), mp.cos(inc), mp.sin(inc), mp.cos(argp), mp.sin(argp)
    P = [cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si]
    Q = [-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si]
    return P, Q


def construct(e, q, inc, raan, argp, nu1, dnu, M, mu=1.0):
    """Exact (DPS-digit) states of the orbit (e, periapsis q, orientation) at true anomalies nu1 and
    nu1 + dnu, and the time of flight between them with M additional complete revolutions.

    Returns (r1, r2, tof, z0, long_way) where z0 is the universal variable of the transfer
    (z = dE^2 elliptic, -dH^2 hyperbolic) and long_way says whether the transfer angle exceeds pi."""
    e, q, mu = mp.mpf(e), mp.mpf(q), mp.mpf(mu)
    nu1, dnu = mp.mpf(nu1), mp.mpf(dnu)
    nu2 = nu1 + dnu
    p = q * (1 + e)
    P, Q = _rot(mp.mpf(inc), mp.mpf(raan), mp.mpf(argp))

    def pos(nu):
        r = p / (1 + e * mp.cos(nu))
        return [r * (mp.cos(nu) * a + mp.sin(nu) * b) for a, b in zip(P, Q)]

    if e < 1:
        a = p / (1 - e * e)
        n = mp.sqrt(mu / a ** 3)

        def ecc(nu):  # eccentric anomaly, continuous in nu
            k = mp.floor((nu + mp.pi) / (2 * mp.pi))
            nr = nu - 2 * mp.pi * k
            E = 2 * mp.atan(mp.sqrt((1 - e) / (1 + e)) * mp.tan(nr / 2))
            return E + 2 * mp.pi * k

        E1, E2 = ecc(nu1), ecc(nu2)
        dE = E2 - E1
        tof = (dE - e * (mp.sin(E2) - mp.sin(E1))) / n + M * 2 * mp.pi / n
        z0 = (dE + 2 * mp.pi * M) ** 2
    else:
        a = p / (e * e - 1)
        n = mp.sqrt(mu / a ** 3)

        def hyp(nu):
            return 2 * mp.atanh(mp.sqrt((e - 1) / (e + 1)) * mp.tan(nu / 2))

        H1, H2 = hyp(nu1), hyp(nu2)
        tof = (e * (mp.sinh(H2) - mp.sinh(H1)) - (H2 - H1)) / n
        z0 = -(H2 - H1) ** 2
    ang = dnu % (2 * mp.pi)
    return pos(nu1), pos(nu2), tof, z0, ang > mp.pi


def reference(r1, r2, tof, mu, long_way, M, z0):
    """Exact references for the double-rounded problem: [(v1, v2, a)] for M = 0, or the two
    M-revolution solutions ordered short-period then long-period. Raises RuntimeError if the
    problem is too close to the double root (existence undetermined) or cannot be bracketed."""
    uv = UV(r1, r2, tof, mu, long_way)
    F = lambda z: uv.t(z) - uv.tof  # noqa: E731
    tol = mp.mpf(10) ** (-(mp.mp.dps - 8))
    if M == 0:
        hi = 4 * mp.pi ** 2
        lo = -mp.inf
        a, b, fa, fb = _bracket(F, mp.mpf(z0), lo, hi, True)
        z = a if a == b else _illinois(F, a, b, fa, fb, tol)
        v1, v2 = uv.velocities(z)
        return [(v1, v2, uv.sma(z))], [z]
    lo, hi = (2 * mp.pi * M) ** 2, (2 * mp.pi * (M + 1)) ** 2
    z0 = mp.mpf(z0)
    d = mp.mpf(10) ** -20 * z0
    increasing = F(z0 + d) > F(z0 - d)
    a, b, fa, fb = _bracket(F, z0, lo, hi, increasing)
    zc = a if a == b else _illinois(F, a, b, fa, fb, tol)
    if abs(zc - z0) > mp.mpf(10) ** -8 * z0:
        raise RuntimeError("refined root moved away from the constructed one (near-double root)")
    # minimum of t(z) on the far side, then the second root between it and the interval end
    eps = mp.mpf(10) ** -(mp.mp.dps - 12)
    if increasing:  # constructed root right of the minimum: minimum and second root to the left
        zm = _golden_min(lambda z: uv.t(z), lo * (1 + eps), zc, mp.mpf(10) ** -15)
        if not F(zm) < 0:
            raise RuntimeError("tof not above the minimum (near-double root)")
        zl = lo * (1 + eps)
        while F(zl) < 0:
            zl = lo + (zl - lo) / 1000
        zo = _illinois(F, zl, zm, F(zl), F(zm), tol)
    else:
        zm = _golden_min(lambda z: uv.t(z), zc, hi * (1 - eps), mp.mpf(10) ** -15)
        if not F(zm) < 0:
            raise RuntimeError("tof not above the minimum (near-double root)")
        zh = hi * (1 - eps)
        while F(zh) < 0:
            zh = hi - (hi - zh) / 1000
        zo = _illinois(F, zm, zh, F(zm), F(zh), tol)
    sols = []
    for z in (zc, zo):
        v1, v2 = uv.velocities(z)
        sols.append((v1, v2, uv.sma(z)))
    order = sorted(range(2), key=lambda i: sols[i][2])  # short-period (smaller a) first
    return [sols[i] for i in order], [(zc, zo)[i] for i in order]


def _chord(F, z0, dF, maxit=12):
    """Root of F near z0 by chord-Newton with the fixed slope dF (for roots very close to z0).
    Returns None if it does not converge or moves more than 1e-8 relative away from z0 (the
    caller then brackets). Near a multi-revolution minimum dF is close to zero and an unguarded
    chord step can throw z far outside the branch, where evaluating t(z) is astronomically slow."""
    if not dF or not mp.isfinite(dF):
        return None
    z = z0
    reach = mp.mpf(10) ** -8 * (abs(z0) + mp.mpf(10) ** -10)
    for _ in range(maxit):
        f = F(z)
        if not mp.isfinite(f):
            return None
        step = f / dF
        z -= step
        if abs(z - z0) > reach:
            return None
        if abs(step) <= mp.mpf(10) ** -(mp.mp.dps - 6) * (abs(z) + mp.mpf(10) ** -30):
            return z
    return None


def conditioning(r1, r2, tof, long_way, M, zs, refs, rng=None):
    """kappa: the largest relative change of the exact solution(s) when any one of the 7 input doubles
    (r1, r2, tof) is moved by one ulp. No double-precision solver can be expected to do better than
    this on the given inputs. (Moving all inputs at once can underestimate it: an r1 and an r2
    component moved the same way cancel exactly in the chord.) This is a lower bound on the effect of
    the worst 1-ulp perturbation, so grading against it never excuses more error than the inputs
    explain. NaN if a perturbed problem cannot be solved (e.g. it no longer has an M-revolution
    solution: existence itself is then undetermined)."""
    kap = 0.0
    y0 = np.array(list(r1) + list(r2) + [tof])
    base = UV(r1, r2, tof, 1.0, long_way)
    slopes = []
    for z0 in zs:
        dd = mp.mpf(10) ** -25 * (abs(z0) + mp.mpf(10) ** -10)
        slopes.append((base.t(z0 + dd) - base.t(z0 - dd)) / (2 * dd))
    for k in range(7):
        y = y0.copy()
        y[k] = np.nextafter(y[k], np.inf)
        uv = UV(list(y[:3]), list(y[3:6]), float(y[6]), 1.0, long_way)
        F = lambda z: uv.t(z) - uv.tof  # noqa: E731
        full = None  # all roots of the perturbed problem, found from scratch if the chord fails
        for j, (z0, ref, dF) in enumerate(zip(zs, refs, slopes)):
            z = _chord(F, z0, dF)  # the perturbed root is usually within ~1e-16 relative of z0
            if z is None:
                # near a multi-revolution minimum (slope ~ 0) the perturbed root can move far and
                # local bracketing can pick the wrong side: solve the perturbed problem from scratch
                if full is None:
                    try:
                        full = uv_roots(list(y[:3]), list(y[3:6]), float(y[6]), 1.0, M, long_way=long_way)[0]
                    except RuntimeError:
                        return float("nan")
                if len(full) != len(zs):
                    # the perturbed problem has a different number of solutions: for M >= 1 existence
                    # depends on the last bit of the inputs (undetermined); inf, as condition.py does
                    return float("inf") if M else float("nan")
                z = full[j]
            v1, v2 = uv.velocities(z)
            w = [float(x) for x in v1 + v2]
            kap = max(kap, math.dist(w[:3], ref[:3]) / math.hypot(*ref[:3]), math.dist(w[3:], ref[3:]) / math.hypot(*ref[3:]))
    return kap


def uv_roots(r1, r2, tof, mu=1.0, M=0, retrograde=False, long_way=None):
    """Roots z of the universal-variable equation for an arbitrary problem (at the current mp
    precision): [z] for M = 0, [z_short, z_long] for M >= 1 (short-period = smaller a), or []
    if tof is below the minimum time. Also returns long_way (taken from the argument if given,
    otherwise from the direction of r1 x r2 and `retrograde`). Used by reference_solution."""
    r1 = [float(x) for x in r1]; r2 = [float(x) for x in r2]
    if long_way is None:
        if retrograde not in (True, False):
            raise ValueError(f"retrograde must be True or False, got {retrograde!r}")
        hz = r1[0] * r2[1] - r1[1] * r2[0]
        long_way = (hz < 0) != bool(retrograde)
    uv = UV(r1, r2, tof, mu, long_way)
    F = lambda z: uv.t(z) - uv.tof  # noqa: E731
    tol = mp.mpf(10) ** (-(mp.mp.dps - 8))
    if M == 0:
        # start where y(z) > 0 (for short-way transfers y <= 0 below some z: t -> 0 there)
        z0 = mp.mpf(0)
        while not mp.isfinite(F(z0)):
            z0 = (z0 + 4 * mp.pi ** 2) / 2
        a, b, fa, fb = _bracket(F, z0, -mp.inf, 4 * mp.pi ** 2, True)
        return [a if a == b else _illinois(F, a, b, fa, fb, tol)], long_way, uv
    lo, hi = (2 * mp.pi * M) ** 2, (2 * mp.pi * (M + 1)) ** 2
    eps = mp.mpf(10) ** -(mp.mp.dps - 12)
    zl, zh = lo * (1 + eps), hi * (1 - eps)
    zm = _golden_min(lambda z: uv.t(z), zl, zh, mp.mpf(10) ** -(mp.mp.dps // 2))
    if not F(zm) < 0:
        return [], long_way, uv
    while F(zl) < 0:
        zl = lo + (zl - lo) / 1000
    while F(zh) < 0:
        zh = hi - (hi - zh) / 1000
    za = _illinois(F, zl, zm, F(zl), F(zm), tol)
    zb = _illinois(F, zm, zh, F(zm), F(zh), tol)
    return sorted([za, zb], key=uv.sma), long_way, uv


def reference_solution(r1, r2, tof, mu=1.0, M=0, retrograde=False, dps=DPS):
    """Independent high-precision solution of an arbitrary Lambert problem (no construction needed).

    Universal variables at `dps` digits. Zero-rev: the unique root of the monotone t(z), bracketed
    from z = 0. M >= 1: the minimum of t(z) on ((2 pi M)^2, (2 pi (M+1))^2) by golden-section
    search, then one root on each side. Returns a list of (v1, v2) as float arrays: one entry for
    M = 0, [short-period, long-period] for M >= 1, or [] if tof is below the minimum time.

        >>> from geelam.validate import reference_solution
        >>> [(v1, v2)] = reference_solution([1, 0, 0], [0, 1, 0], 1.0)
    """
    if mp is None:
        raise ImportError("reference_solution needs mpmath")
    with mp.workdps(dps):
        zs, _, uv = uv_roots(r1, r2, tof, mu, M, retrograde)
        return [tuple(np.array([float(x) for x in w]) for w in uv.velocities(z)) for z in zs]


# ------------------------------------------------------------------------------------ problem families

FAMILIES = {
    "zero": "random zero-revolution: 70% elliptic e~U(0,0.98), 20% hyperbolic e=1+10^U(-3,1), 10% near-parabolic |e-1|=10^U(-9,-3)",
    "mrev": "random multi-revolution: e~U(0,0.95); M: 50% U{1..10}, 30% 10^U(1,3), 20% 10^U(3,6)",
    "near_singular": "transfer angle within 10^U(-12,-3) of 0, pi or 2 pi (zero- and multi-rev); near-parabolic |e-1|=10^U(-14,-6)",
    "hyperbolic": "extreme hyperbolic: e = 10^U(0.05, 6), periapsis 10^U(-2, 2), anomalies up to 99.9% of the asymptote",
    "tof": "extreme time of flight: near-parabolic ellipses through apoapsis (T/T_parabolic up to ~1e15) and M = 10^U(5, 8)",
}


def draw(family, rng):
    """One problem description (double-precision parameters; construction is exact from these)."""
    u = rng.random
    inc, raan, argp = math.acos(1 - 2 * u()), 2 * math.pi * u(), 2 * math.pi * u()
    q = 10 ** rng.uniform(-1, 1)
    M = 0
    if family == "zero":
        k = u()
        if k < 0.7:
            e = 0.98 * u()
        elif k < 0.9:
            e = 1 + 10 ** rng.uniform(-3, 1)
        else:
            e = 1 + (1 if u() < 0.5 else -1) * 10 ** rng.uniform(-9, -3)
    elif family == "mrev":
        e = 0.95 * u()
        k = u()
        M = int(rng.integers(1, 11)) if k < 0.5 else int(10 ** rng.uniform(1, 3)) if k < 0.8 else int(10 ** rng.uniform(3, 6))
    elif family == "near_singular":
        k = u()
        if k < 0.8:
            e = 0.95 * u() if u() < 0.75 else 1 + 10 ** rng.uniform(-2, 0.7)
            M = int(rng.integers(1, 101)) if (e < 1 and u() < 0.3) else 0
        else:
            e = 1 + (1 if u() < 0.5 else -1) * 10 ** rng.uniform(-14, -6)
    elif family == "hyperbolic":
        e = 10 ** rng.uniform(0.05, 6)
        q = 10 ** rng.uniform(-2, 2)
    elif family == "tof":
        if u() < 0.5:
            e = 1 - 10 ** rng.uniform(-12, -2)
        else:
            e = 0.9 * u()
            M = int(10 ** rng.uniform(5, 8))
    else:
        raise ValueError(family)
    # anomalies
    if e < 1:
        if family == "near_singular" and k < 0.8:
            d = 10 ** rng.uniform(-12, -3)
            base = [0.0, math.pi, 2 * math.pi][int(rng.integers(0, 3))]
            dnu = base + (d if base == 0 else -d if base == 2 * math.pi else (d if u() < 0.5 else -d))
            nu1 = math.pi * (2 * u() - 1)
        elif family == "tof" and M == 0:
            nu1 = math.pi * u() * 0.9          # on the way out, then through apoapsis
            dnu = (math.pi - nu1) + math.pi * u() * 0.9 + 1e-3
        else:
            nu1 = math.pi * (2 * u() - 1)
            dnu = 2 * math.pi * u()
            while min(dnu % math.pi, math.pi - dnu % math.pi) < 1e-3:
                dnu = 2 * math.pi * u()
    else:
        nuinf = math.acos(-1 / e)
        frac = 0.999 if family == "hyperbolic" else 0.98
        if family == "near_singular" and k < 0.8:
            d = 10 ** rng.uniform(-12, -3)
            nu1 = nuinf * frac * (2 * u() - 1)
            if nu1 + d >= nuinf * frac:
                nu1 = nuinf * frac - 2 * d
            dnu = d
        else:
            while True:
                nu1 = nuinf * frac * (2 * u() - 1)
                dnu = (nuinf * frac - nu1) * u()
                if dnu > 1e-3 and abs(dnu - math.pi) > 1e-3:
                    break
    return dict(e=e, q=q, inc=inc, raan=raan, argp=argp, nu1=nu1, dnu=dnu, M=M)


def make_case(args):
    """(family, seed, index) -> dict with the double problem, its exact references and metadata."""
    family, seed, i = args[:3]
    with_kappa = args[3] if len(args) > 3 else True
    rng = np.random.default_rng([seed, i])
    mp.mp.dps = DPS
    p = draw(family, rng)
    try:
        r1, r2, tof, z0, long_way = construct(p["e"], p["q"], p["inc"], p["raan"], p["argp"], p["nu1"], p["dnu"], p["M"])
        # prograde about +z required by the benchmark file format: if the orbit is retrograde, mirror
        # it through the xz plane (y -> -y), which reverses the z component of the angular momentum
        # and leaves the problem's geometry (radii, transfer angle, time) unchanged
        h = r1[0] * r2[1] - r1[1] * r2[0]
        if (h < 0) != long_way:
            r1 = [r1[0], -r1[1], r1[2]]; r2 = [r2[0], -r2[1], r2[2]]
        r1d = [float(x) for x in r1]; r2d = [float(x) for x in r2]; tofd = float(tof)
        # the double-rounded problem must still have the same transfer-angle class
        hd = r1d[0] * r2d[1] - r1d[1] * r2d[0]
        if hd == 0 or (hd < 0) != long_way:
            return None
        sols, zs = reference(r1d, r2d, tofd, 1.0, long_way, p["M"], z0)
    except (RuntimeError, ZeroDivisionError, ValueError):
        return None
    ref = [[float(x) for x in s[0] + s[1]] for s in sols]
    kappa = conditioning(r1d, r2d, tofd, long_way, p["M"], zs, ref, rng) if with_kappa else float("nan")
    # transfer angle (metadata; some solvers take it as input): atan2 form, accurate near 0 and pi
    hx = r1d[1] * r2d[2] - r1d[2] * r2d[1]; hy = r1d[2] * r2d[0] - r1d[0] * r2d[2]
    theta = math.atan2(math.sqrt(hx * hx + hy * hy + hd * hd), r1d[0] * r2d[0] + r1d[1] * r2d[1] + r1d[2] * r2d[2])
    theta = 2 * math.pi - theta if long_way else theta
    return dict(r1=r1d, r2=r2d, tof=tofd, theta=theta, M=p["M"], ref=ref, e=p["e"], dnu=p["dnu"], kappa=kappa,
                z=[mp.nstr(z, 40) for z in zs], long_way=bool(long_way))


def generate(family, n, seed=1, workers=None, chunksize=64, with_kappa=True):
    """n constructed problems of a family (dropped draws are replaced), using a process pool.
    Draws whose construction or reference fails (about 0.1%: rounding moved the transfer angle
    across pi, or a near-double root) are skipped and counted in the returned `skipped`."""
    out, i, skipped = [], 0, 0
    with Pool(workers) as pool:
        while len(out) < n:
            need = n - len(out)
            batch = [(family, seed, j, with_kappa) for j in range(i, i + int(need * 1.05) + 8)]
            i += len(batch)
            for c in pool.imap(make_case, batch, chunksize=chunksize):
                if c is None:
                    skipped += 1
                elif len(out) < n:
                    out.append(c)
    return out, skipped


# ------------------------------------------------------------------------------------ grading


def grade(cases):
    """Solve every case with g-lam and compare with the references. Returns a results dict."""
    import geelam

    r1 = np.array([c["r1"] for c in cases]); r2 = np.array([c["r2"] for c in cases])
    tof = np.array([c["tof"] for c in cases]); Ms = np.array([c["M"] for c in cases])
    err = np.full(len(cases), np.inf)
    status = np.zeros(len(cases), dtype=int)
    for M in np.unique(Ms):
        idx = np.nonzero(Ms == M)[0]
        if M == 0:
            v1, v2, st = geelam.solve(r1[idx], r2[idx], tof[idx], M=0)
            ref = np.array([cases[i]["ref"][0] for i in idx])
            e = np.maximum(np.linalg.norm(v1 - ref[:, :3], axis=1) / np.linalg.norm(ref[:, :3], axis=1),
                           np.linalg.norm(v2 - ref[:, 3:], axis=1) / np.linalg.norm(ref[:, 3:], axis=1))
            err[idx] = np.where(st == 0, e, np.inf); status[idx] = st
            continue
        es = []
        for k, br in enumerate(("short", "long")):
            v1, v2, st = geelam.solve(r1[idx], r2[idx], tof[idx], M=int(M), branch=br)
            ref = np.array([cases[i]["ref"][k] for i in idx])
            e = np.maximum(np.linalg.norm(v1 - ref[:, :3], axis=1) / np.linalg.norm(ref[:, :3], axis=1),
                           np.linalg.norm(v2 - ref[:, 3:], axis=1) / np.linalg.norm(ref[:, 3:], axis=1))
            es.append(np.where(st == 0, e, np.inf)); status[idx] = np.maximum(status[idx], st)
        err[idx] = np.maximum(es[0], es[1])
    kappa = np.array([c.get("kappa", np.nan) for c in cases])
    return dict(err=err, status=status, M=Ms, kappa=kappa)


def summary(name, res, threshold=1e-8):
    """One-line summary. 'fails' counts errors above the threshold; 'beyond 10k' counts errors above
    max(threshold, 10 kappa), i.e. failures that the conditioning of the inputs does not explain."""
    e, k = res["err"], res["kappa"]
    fin = e[np.isfinite(e)]
    q = lambda p: np.quantile(fin, p) if len(fin) else np.nan  # noqa: E731
    fails = int((~(e <= threshold)).sum())
    lim = np.maximum(threshold, 10 * np.nan_to_num(k, nan=np.inf))
    beyond = int((~(e <= lim)).sum())
    return (f"{name:14s} n={len(e):8d} median={q(.5):.2e} p99={q(.99):.2e} p99.9={q(.999):.2e} "
            f"max={fin.max() if len(fin) else np.nan:.2e} unsolved={int((res['status'] != 0).sum())} "
            f"fails(>{threshold:g})={fails} beyond_10kappa={beyond}")


def main(argv=None):
    if mp is None:
        print("geelam.validate needs mpmath: pip install mpmath", file=sys.stderr)
        return 2
    ap = argparse.ArgumentParser(prog="python -m geelam.validate", description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="Families:\n" + "\n".join(f"  {k:14s} {v}" for k, v in FAMILIES.items()))
    ap.add_argument("--n", type=int, default=2000, help="problems per family (default 2000)")
    ap.add_argument("--families", default="zero,mrev,near_singular,hyperbolic,tof")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=None, help="processes for the reference computation")
    ap.add_argument("--threshold", type=float, default=1e-8, help="error counted as a failure (default 1e-8)")
    a = ap.parse_args(argv)
    import geelam
    print(f"g-lam {geelam.__version__}: {a.n} constructed problems per family, seed {a.seed}, references at {DPS} digits")
    bad = 0
    for fam in a.families.split(","):
        t0 = time.time()
        cases, skipped = generate(fam, a.n, a.seed, a.workers)
        res = grade(cases)
        print(summary(fam, res, a.threshold) + f" skipped_draws={skipped} ({time.time() - t0:.0f} s)")
        lim = np.maximum(a.threshold, 10 * np.nan_to_num(res["kappa"], nan=np.inf))
        bad += int((~(res["err"] <= lim)).sum()) + int((res["status"] != 0).sum())
    print("PASS: every problem solved, every error within max(threshold, 10 x conditioning floor)" if bad == 0
          else f"FAIL: {bad} problems unsolved or beyond max(threshold, 10 x conditioning floor)")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
