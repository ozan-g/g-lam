"""Mission scenarios built on the orbits of real bodies (adds to src/bench/gencases_scenarios.cpp).

Each scenario is a family of Lambert problems a mission designer would actually solve. Orbital
elements are approximate published values (rounded; heliocentric ecliptic J2000 for small bodies,
planet-equatorial for moons); where an epoch matters (the 1I/'Oumuamua intercept) the real one is
used, elsewhere the phase is randomised. A Lambert benchmark needs representative geometry, not an
ephemeris, so the rounding does not matter; the values are listed so anyone can regenerate the sets.

  earth_neo        Earth -> near-Earth asteroids (Bennu, Apophis, Didymos, Ryugu, Eros); TOF 60-900 d; M up to the bound
  earth_comet      Earth -> comet 67P/Churyumov-Gerasimenko (e = 0.64); TOF 200-3000 d
  oumuamua         Earth -> 1I/'Oumuamua (hyperbolic, e = 1.20) intercepts, departures 2014-2017; TOF 30-1200 d
  saturn_moons     Saturn system tour legs among Enceladus, Tethys, Dione, Rhea, Titan; TOF 0.3-16 d; all M
  cislunar         Earth-centred: LEO <-> lunar distance; TOF 1-12 d; all M
  gto_geo          GTO points -> GEO slots; TOF 2-30 h; all M

Outputs (benchmark format, mu = 1 in a per-scenario canonical unit), in data/scenarios/:
  <name>_zero.bin, <name>_mrev.bin                    full sets (timing)
  <name>_zero_acc.bin/.ref.bin, <name>_mrev_acc.bin/.ref.bin    3000-case samples with 50-digit references
For multi-rev every M = 1 .. floor(T/pi) is included (T_min(M) > M pi, docs/tmin_bound.md, so no
larger M can have a solution); existence is decided by the independent reference.

Usage: python validation/gen_scenarios_real.py [n_full=100000] [n_acc=3000] [workers]
"""
import math
import os
import struct
import sys
from multiprocessing import Pool

import numpy as np

import geelam.validate as V

G = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(G, "data", "scenarios")
AU, MU_SUN, MU_EARTH, MU_SATURN = 1.495978707e8, 1.32712440018e11, 398600.4418, 3.7931206e7
D2R = math.pi / 180

# a [AU] (or q for hyperbolic), e, i, node, argp [deg]
SMALL_BODIES = {
    "bennu": (1.1264, 0.2037, 6.035, 2.061, 66.22),
    "apophis": (0.9224, 0.1911, 3.339, 204.06, 126.67),
    "didymos": (1.6427, 0.3840, 3.408, 73.20, 319.3),
    "ryugu": (1.1896, 0.1902, 5.884, 251.6, 211.4),
    "eros": (1.4579, 0.2229, 10.83, 304.3, 178.8),
    "67p": (3.4630, 0.6410, 7.04, 50.14, 12.78),
}
OUMUAMUA = dict(q=0.2559, e=1.2011, i=122.74, node=24.60, argp=241.81, tp=2458006.0)  # perihelion 2017-09-09
SATURN_MOONS = {"enceladus": (238042, 0.02), "tethys": (294672, 1.09), "dione": (377415, 0.02),
                "rhea": (527068, 0.35), "titan": (1221865, 0.33)}  # a [km], inclination to Saturn's equator [deg]


def rot(i, node, argp):
    cO, sO, ci, si, cw, sw = math.cos(node), math.sin(node), math.cos(i), math.sin(i), math.cos(argp), math.sin(argp)
    return (np.array([cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si]),
            np.array([-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si]))


def pos_ell(a, e, i, node, argp, M):
    E = M
    for _ in range(50):
        E -= (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    P, Q = rot(i, node, argp)
    return a * (math.cos(E) - e) * P + a * math.sqrt(1 - e * e) * math.sin(E) * Q


def pos_hyp(q, e, i, node, argp, Mh):
    a = q / (e - 1)
    H = math.asinh(Mh / e)
    for _ in range(80):
        H -= (e * math.sinh(H) - H - Mh) / (e * math.cosh(H) - 1)
    P, Q = rot(i, node, argp)
    return a * (e - math.cosh(H)) * P + a * math.sqrt(e * e - 1) * math.sinh(H) * Q


def earth(jd):
    # JPL "Approximate Positions of the Planets", Table 1, Earth-Moon barycentre
    T = (jd - 2451545.0) / 36525.0
    a, e, I = 1.00000261 + 0.00000562 * T, 0.01671123 - 0.00004392 * T, (-0.00001531 - 0.01294668 * T) * D2R
    L, wb = (100.46457166 + 35999.37244981 * T) * D2R, (102.93768193 + 0.32327364 * T) * D2R
    return pos_ell(a * AU, e, I, 0.0, wb, math.remainder(L - wb, 2 * math.pi))


def scenario(name, rng):
    """One problem: (r1, r2 [km], tof [s], mu)."""
    u = rng.random
    if name == "earth_neo" or name == "earth_comet":
        body = "67p" if name == "earth_comet" else ["bennu", "apophis", "didymos", "ryugu", "eros"][int(rng.integers(5))]
        a, e, i, node, argp = SMALL_BODIES[body]
        jd0 = 2461772.5 + 2557 * u()                         # departures 2028-2035
        tof_d = (200 + 2800 * u()) if body == "67p" else (60 + 840 * u())
        n = math.sqrt(MU_SUN / (a * AU) ** 3)
        M0 = 2 * math.pi * u()                               # randomised phase
        r1 = earth(jd0)
        r2 = pos_ell(a * AU, e, i * D2R, node * D2R, argp * D2R, M0 + n * tof_d * 86400)
        return r1, r2, tof_d * 86400, MU_SUN
    if name == "oumuamua":
        o = OUMUAMUA
        jd0 = 2456658.5 + 1460 * u()                         # departures 2014-01-01 .. 2017-12-31
        tof_d = 30 + 1170 * u()
        a = o["q"] * AU / (o["e"] - 1)
        n = math.sqrt(MU_SUN / a ** 3)
        r2 = pos_hyp(o["q"] * AU, o["e"], o["i"] * D2R, o["node"] * D2R, o["argp"] * D2R, n * (jd0 + tof_d - o["tp"]) * 86400)
        return earth(jd0), r2, tof_d * 86400, MU_SUN
    if name == "saturn_moons":
        names = list(SATURN_MOONS)
        k1, k2 = rng.choice(len(names), 2, replace=False)
        (a1, i1), (a2, i2) = SATURN_MOONS[names[k1]], SATURN_MOONS[names[k2]]
        r1 = pos_ell(a1, 0.0, i1 * D2R, 2 * math.pi * u(), 0.0, 2 * math.pi * u())
        r2 = pos_ell(a2, 0.0, i2 * D2R, 2 * math.pi * u(), 0.0, 2 * math.pi * u())
        return r1, r2, (0.3 + 15.7 * u()) * 86400, MU_SATURN
    if name == "cislunar":
        leo = pos_ell(6678.0, 0.0, 28.5 * D2R, 2 * math.pi * u(), 0.0, 2 * math.pi * u())
        moon = pos_ell(384400.0, 0.0549, (23.44 + 5.145 * (2 * u() - 1)) * D2R, 2 * math.pi * u(), 2 * math.pi * u(), 2 * math.pi * u())
        r1, r2 = (leo, moon) if u() < 0.5 else (moon, leo)
        return r1, r2, (1 + 11 * u()) * 86400, MU_EARTH
    if name == "gto_geo":
        gto = pos_ell((6578.0 + 42164.0) / 2, (42164.0 - 6578.0) / (42164.0 + 6578.0), 27.0 * D2R, 2 * math.pi * u(), 0.0, 2 * math.pi * u())
        geo = pos_ell(42164.0, 0.0, 0.05 * D2R * u(), 2 * math.pi * u(), 0.0, 2 * math.pi * u())
        return gto, geo, (2 + 28 * u()) * 3600, MU_EARTH
    raise ValueError(name)


UNITS = {"earth_neo": AU, "earth_comet": AU, "oumuamua": AU, "saturn_moons": 1221865.0, "cislunar": 6678.0, "gto_geo": 42164.0}
MUS = {"earth_neo": MU_SUN, "earth_comet": MU_SUN, "oumuamua": MU_SUN, "saturn_moons": MU_SATURN, "cislunar": MU_EARTH, "gto_geo": MU_EARTH}


def canonical(name, r1, r2, tof):
    """Scale to mu = 1 with distance unit UNITS[name]. The benchmark format has no direction flag:
    every leg is the prograde transfer (counter-clockwise about +z: the ecliptic north for the
    heliocentric scenarios, the planet's north for the others), which is the realistic choice.
    Returns r1, r2, tof, theta (prograde transfer angle), T (Izzo's non-dimensional time)."""
    L = UNITS[name]; TU = math.sqrt(L ** 3 / MUS[name])
    r1, r2, tof = np.array(r1) / L, np.array(r2) / L, tof / TU
    h = np.cross(r1, r2)
    th = math.atan2(np.linalg.norm(h), r1 @ r2)
    if h[2] < 0:
        th = 2 * math.pi - th
    R1, R2, c = np.linalg.norm(r1), np.linalg.norm(r2), np.linalg.norm(r2 - r1)
    s = (R1 + R2 + c) / 2
    T = tof * math.sqrt(2 / s) / s
    return r1, r2, tof, th, T


def make(args):
    """Problem i of a scenario: (record without M, list of feasible-by-bound M)."""
    name, seed, i = args
    rng = np.random.default_rng([seed, i])
    r1, r2, tof, mu = scenario(name, rng)
    r1, r2, tof, th, T = canonical(name, r1, r2, tof)
    if abs(math.sin(th)) < 1e-12:   # exactly collinear: no transfer plane (the solver reports it)
        return None
    return list(r1) + list(r2) + [tof, th], int(math.floor(T / math.pi))


def ref(rec):
    """50-digit reference record: zero-rev (v1 v2 0), or multi-rev (exists v1s v2s v1l v2l 0)."""
    r1, r2, tof = rec[0:3], rec[3:6], rec[6]
    if len(rec) == 8:
        [(v1, v2)] = V.reference_solution(r1, r2, tof, 1.0, 0)
        return list(v1) + list(v2) + [0.0]
    sols = V.reference_solution(r1, r2, tof, 1.0, int(rec[8]))
    if not sols:
        return [0.0] * 14
    return [1.0] + list(sols[0][0]) + list(sols[0][1]) + list(sols[1][0]) + list(sols[1][1]) + [0.0]


def write(path, recs, w):
    with open(path, "wb") as f:
        f.write(struct.pack("<q", len(recs)))
        f.write(np.array(recs, dtype="<f8").reshape(len(recs), w).tobytes())
    print(f"  {os.path.relpath(path, G)}: {len(recs)} records", flush=True)


def main():
    n_full = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    n_acc = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else None
    os.makedirs(OUT, exist_ok=True)
    with Pool(workers) as pool:
        for si, name in enumerate(UNITS):
            probs = [p for p in pool.imap(make, [(name, 100 + si, i) for i in range(n_full)], chunksize=512) if p]
            write(f"{OUT}/{name}_zero.bin", [p[0] for p in probs], 8)
            mrev = [p[0] + [float(M)] for p in probs for M in range(1, p[1] + 1)]
            if mrev:
                write(f"{OUT}/{name}_mrev.bin", mrev, 9)
            # accuracy samples: separate draws, references only for the sampled records
            rng = np.random.default_rng(300 + si)
            acc = [p for p in pool.imap(make, [(name, 200 + si, i) for i in range(n_acc)], chunksize=64) if p]
            zero = [p[0] for p in acc]
            write(f"{OUT}/{name}_zero_acc.bin", zero, 8)
            write(f"{OUT}/{name}_zero_acc.ref.bin", pool.map(ref, zero, chunksize=16), 7)
            pairs = [p[0] + [float(M)] for p in acc for M in range(1, p[1] + 1)]
            if pairs:
                pairs = [pairs[k] for k in rng.permutation(len(pairs))[:n_acc]]
                write(f"{OUT}/{name}_mrev_acc.bin", pairs, 9)
                write(f"{OUT}/{name}_mrev_acc.ref.bin", pool.map(ref, pairs, chunksize=4), 14)


if __name__ == "__main__":
    main()
