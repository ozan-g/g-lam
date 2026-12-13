"""Independent 80-digit reference: universal-variable Lambert solver (zero and multi-rev).

Purpose: show that the accuracy figures do not depend on a formulation shared with g-lam.
This solver shares NOTHING with g-lam or with ref.py / ref_mrev.py:
  - no Lancaster/Izzo variables (lambda, x, T), no Lagrange time equation, no Izzo velocity
    reconstruction;
  - unknown: the universal variable z = chi^2/a (Bate-Mueller-White / Vallado formulation),
    Stumpff functions C(z), S(z) evaluated by power series or closed form at 60 digits;
  - time equation:   sqrt(mu) t = chi^3 S(z) + A sqrt(y),  y = R1 + R2 + A (z S - 1)/sqrt(C),
                     chi = sqrt(y / C),  A = +-sqrt(R1 R2 + r1.r2)  (+ short way, - long way);
  - velocities from Lagrange coefficients: f = 1 - y/R1, g = A sqrt(y/mu), gdot = 1 - y/R2,
    v1 = (r2 - f r1)/g, v2 = (gdot r2 - r1)/g;
  - root finding by pure bisection (no derivatives); multi-rev minimum by golden section.
Working precision is 80 digits. Each solution is verified by propagating (r1, v1) for tof with a separately written
Kepler propagator (Newton on Kepler's equation in eccentric/hyperbolic anomaly, NOT universal
variables) and comparing BOTH arrival position and arrival velocity.

Usage:
  python ref_uv.py zero <cases.bin> <out.uvref.bin>     (records: v1[3], v2[3], verify)
  python ref_uv.py mrev <cases.bin> <out.uvref.bin>     (records: exists, v1L, v2L, v1S, v2S, verify)
The output formats equal ref.py / ref_mrev.py, so `bench acc` can read them directly.
Multi-rev record order: short-period solution (smaller semi-major axis) first, then long-period;
this equals ref_mrev.py's (x < x_M, x > x_M) order on every case tested.
"""
import struct
import sys
from multiprocessing import Pool

import mpmath as mp
import numpy as np

DPS = 80  # working precision; results are compared at double precision
MU = 1


def stumpff(z):
    """C(z) = sum (-z)^k/(2k+2)!, S(z) = sum (-z)^k/(2k+3)!; closed form for |z| >= 1."""
    if abs(z) < 1:
        C = S = mp.mpf(0)
        term_c, term_s = mp.mpf(1) / 2, mp.mpf(1) / 6
        k = 0
        while True:
            C += term_c
            S += term_s
            if abs(term_c) < mp.mpf(10) ** (-DPS - 10):
                break
            term_c *= -z / ((2 * k + 3) * (2 * k + 4))
            term_s *= -z / ((2 * k + 4) * (2 * k + 5))
            k += 1
        return C, S
    if z > 0:
        q = mp.sqrt(z)
        return 2 * mp.sin(q / 2) ** 2 / z, (q - mp.sin(q)) / (q * z)
    q = mp.sqrt(-z)
    return (mp.cosh(q) - 1) / (-z), (mp.sinh(q) - q) / (q * (-z))


class Problem:
    def __init__(self, r1, r2, tof, long_way):
        self.r1, self.r2, self.tof = r1, r2, tof
        self.R1, self.R2 = mp.norm(r1), mp.norm(r2)
        dot = sum(r1[i] * r2[i] for i in range(3))
        self.A = (-1 if long_way else 1) * mp.sqrt(self.R1 * self.R2 + dot)

    def yz(self, z):
        C, S = stumpff(z)
        return self.R1 + self.R2 + self.A * (z * S - 1) / mp.sqrt(C), C, S

    def t_of_z(self, z):
        """Time of flight; 0 where y <= 0 (no conic there), which keeps zero-rev t(z) monotone."""
        y, C, S = self.yz(z)
        if y <= 0:
            return mp.mpf(0)
        chi = mp.sqrt(y / C)
        return (chi ** 3 * S + self.A * mp.sqrt(y)) / mp.sqrt(MU)

    def velocities(self, z):
        y, C, S = self.yz(z)
        f = 1 - y / self.R1
        g = self.A * mp.sqrt(y / MU)
        gd = 1 - y / self.R2
        v1 = [(self.r2[i] - f * self.r1[i]) / g for i in range(3)]
        v2 = [(gd * self.r2[i] - self.r1[i]) / g for i in range(3)]
        a = y / (C * z) if z != 0 else mp.inf
        return v1, v2, a


def bisect(F, lo, hi, n=270):
    """Root of a function that changes sign on [lo, hi] (sign of F(lo) taken as reference)."""
    slo = F(lo) > 0
    for _ in range(n):
        mid = (lo + hi) / 2
        if (F(mid) > 0) == slo:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def solve_zero(p):
    zhi = 4 * mp.pi ** 2 * (1 - mp.mpf(10) ** -30)
    F = lambda z: p.t_of_z(z) - p.tof
    zlo = mp.mpf(-1)
    while F(zlo) > 0:
        zlo *= 2
    while F(zhi) < 0:  # extremely long TOF: move closer to the pole
        zhi = 4 * mp.pi ** 2 - (4 * mp.pi ** 2 - zhi) / 1e6
    return bisect(F, zlo, zhi)


def solve_mrev(p, M):
    """Returns (z_long, z_short) or None. t(z) -> inf at both poles of the interval."""
    a = (2 * mp.pi * M) ** 2
    b = (2 * mp.pi * (M + 1)) ** 2
    eps = mp.mpf(10) ** -30 * b
    lo, hi = a + eps, b - eps
    gr = (mp.sqrt(5) - 1) / 2
    c1, c2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
    f1, f2 = p.t_of_z(c1), p.t_of_z(c2)
    for _ in range(300):
        if f1 < f2:
            hi, c2, f2 = c2, c1, f1
            c1 = hi - gr * (hi - lo)
            f1 = p.t_of_z(c1)
        else:
            lo, c1, f1 = c1, c2, f2
            c2 = lo + gr * (hi - lo)
            f2 = p.t_of_z(c2)
    zm = (lo + hi) / 2
    if p.t_of_z(zm) > p.tof:
        return None
    F = lambda z: p.t_of_z(z) - p.tof
    zA = bisect(F, a + eps, zm)
    zB = bisect(F, zm, b - eps)
    # record order as ref_mrev.py: first the short-period solution (smaller semi-major axis),
    # then the long-period one. The order is decided by the physics (a), not by any x variable.
    aA, aB = p.velocities(zA)[2], p.velocities(zB)[2]
    return (zA, zB) if aA < aB else (zB, zA)


# ---- independent verification: Kepler propagation via classical orbital elements ----
def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def safe_newton(f, df, lo, hi, x):
    """Newton kept inside a bracket [lo, hi] of an increasing function (bisection fallback)."""
    tol = mp.mpf(10) ** (-DPS + 4)
    for _ in range(3000):
        fx = f(x)
        if fx > 0:
            hi = x
        else:
            lo = x
        nx = x - fx / df(x)
        if not (lo < nx < hi):
            nx = (lo + hi) / 2
        if abs(nx - x) <= tol * max(1, abs(nx)) or hi - lo <= tol * max(1, abs(hi)):
            return nx
        x = nx
    return x


def kepler_propagate(r0, v0, dt):
    """Propagate with eccentric (or hyperbolic) anomaly: f and g from Delta E (or Delta F).
    Kepler's equation is solved by bracketed Newton: E in [M - e, M + e] (ellipse),
    F in [asinh(M/e), asinh(M/(e-1))] (hyperbola)."""
    R0 = mp.norm(r0)
    v2 = sum(q * q for q in v0)
    a = 1 / (2 / R0 - v2 / MU)
    rv = sum(r0[i] * v0[i] for i in range(3))
    if a > 0:
        n = mp.sqrt(MU / a ** 3)
        ecosE0 = 1 - R0 / a
        esinE0 = rv / mp.sqrt(MU * a)
        E0 = mp.atan2(esinE0, ecosE0)
        e = mp.sqrt(ecosE0 ** 2 + esinE0 ** 2)
        M1 = E0 - esinE0 + n * dt
        E = safe_newton(lambda E: E - e * mp.sin(E) - M1, lambda E: 1 - e * mp.cos(E), M1 - e - 1, M1 + e + 1, M1)
        dEa = E - E0
        f = 1 - a / R0 * (1 - mp.cos(dEa))
        g = dt - mp.sqrt(a ** 3 / MU) * (dEa - mp.sin(dEa))
        r = [f * r0[i] + g * v0[i] for i in range(3)]
        R = mp.norm(r)
        fd = -mp.sqrt(MU * a) / (R * R0) * mp.sin(dEa)
        gd = 1 - a / R * (1 - mp.cos(dEa))
    else:
        aa = -a
        n = mp.sqrt(MU / aa ** 3)
        esinhF0 = rv / mp.sqrt(MU * aa)
        ecoshF0 = 1 + R0 / aa
        e = mp.sqrt(ecoshF0 ** 2 - esinhF0 ** 2)
        F0 = mp.asinh(esinhF0 / e)
        M1 = esinhF0 - F0 + n * dt
        lo, hi = sorted([mp.asinh(M1 / e), mp.asinh(M1 / (e - 1))])
        F = safe_newton(lambda F: e * mp.sinh(F) - F - M1, lambda F: e * mp.cosh(F) - 1, lo - 1, hi + 1, (lo + hi) / 2)
        dFa = F - F0
        f = 1 - aa / R0 * (mp.cosh(dFa) - 1)
        g = dt - mp.sqrt(aa ** 3 / MU) * (mp.sinh(dFa) - dFa)
        r = [f * r0[i] + g * v0[i] for i in range(3)]
        R = mp.norm(r)
        fd = -mp.sqrt(MU * aa) / (R * R0) * mp.sinh(dFa)
        gd = 1 - aa / R * (mp.cosh(dFa) - 1)
    v = [fd * r0[i] + gd * v0[i] for i in range(3)]
    return r, v


def verify(p, v1, v2):
    rp, vp = kepler_propagate(p.r1, v1, p.tof)
    er = mp.norm([rp[i] - p.r2[i] for i in range(3)]) / p.R2
    ev = mp.norm([vp[i] - v2[i] for i in range(3)]) / mp.norm(v2)
    return max(er, ev)


def setup(rec):
    mp.mp.dps = DPS
    r1 = [mp.mpf(float(a)) for a in rec[0:3]]
    r2 = [mp.mpf(float(a)) for a in rec[3:6]]
    tof = mp.mpf(float(rec[6]))
    h = cross(r1, r2)
    # the test sets put the orbit normal at positive z (prograde): long way iff h_z < 0
    return Problem(r1, r2, tof, h[2] < 0)


def case_zero(rec):
    p = setup(rec)
    z = solve_zero(p)
    v1, v2, _ = p.velocities(z)
    return [float(q) for q in v1 + v2] + [float(verify(p, v1, v2))]


def case_mrev(rec):
    p = setup(rec)
    M = int(rec[8])
    zz = solve_mrev(p, M)
    if zz is None:
        return [0.0] + [float("nan")] * 12 + [0.0]
    out, ver = [1.0], mp.mpf(0)
    for z in zz:
        v1, v2, _ = p.velocities(z)
        ver = max(ver, verify(p, v1, v2))
        out += [float(q) for q in v1 + v2]
    return out + [float(ver)]


def main():
    mode, src, dst = sys.argv[1], sys.argv[2], sys.argv[3]
    width = 8 if mode == "zero" else 9
    with open(src, "rb") as f:
        (n,) = struct.unpack("<q", f.read(8))
        data = np.frombuffer(f.read(), dtype="<f8").reshape(n, width)
    fn = case_zero if mode == "zero" else case_mrev
    with Pool() as pool:
        out = pool.map(fn, [tuple(r) for r in data], chunksize=16)
    out = np.asarray(out, dtype="<f8")
    with open(dst, "wb") as f:
        f.write(struct.pack("<q", n))
        f.write(out.tobytes())
    col = out[:, -1]
    print(f"{src}: {n} cases, max verify err (position and velocity) {np.nanmax(col):.2e}")


if __name__ == "__main__":
    main()
