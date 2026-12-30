# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""Search for problems whose true error is larger than geelam.error_estimate (docs/error_estimate.md).

Every regime has its own sampler. The search keeps the problems with the largest true error / estimate, changes their
parameters a little, and tries again; every problem is also solved with its inputs moved by up to 3 units in the last place,
which draws new rounding errors at the same place. Reference: the universal variables of geelam.validate at 50 digits, and at
150 for every ratio above 0.3. A ratio above 1 is a false negative.

    python validation/attack_estimate.py [--seconds 60] [--seed 1] [--csv worst.csv]
"""
import argparse
import csv
import math
import os
import sys
import time
from multiprocessing import Pool

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geelam  # noqa: E402
import hunt  # noqa: E402
from geelam import validate as V  # noqa: E402

# parameters of a problem: log10 ratio of the radii, angle in rad, M, log10 of T (M = 0) or of T / Tmin - 1, orientation seed
REGIMES = {
    "minimum time, 1e-15 to 1e-2 above": lambda g: (g.uniform(-1, 1), g.uniform(.05, 6.23), int(g.choice([1, 2, 3, 7, 40, 1000])), g.uniform(-15, -2)),
    "transfer angle near 0": lambda g: (g.uniform(-1, 1), 10 ** g.uniform(-12, -1), 0 if g.random() < .6 else int(g.integers(1, 6)), None),
    "transfer angle near 180": lambda g: (g.uniform(-1, 1), math.pi + g.choice([-1, 1]) * 10 ** g.uniform(-12, -1), 0 if g.random() < .6 else int(g.integers(1, 6)), None),
    "transfer angle near 360": lambda g: (g.uniform(-1, 1), 2 * math.pi - 10 ** g.uniform(-12, -1), 0 if g.random() < .6 else int(g.integers(1, 6)), None),
    "r1 close to r2": lambda g: (g.choice([-1, 1]) * 10 ** g.uniform(-13, -1), 10 ** g.uniform(-13, -1), 0 if g.random() < .6 else int(g.integers(1, 6)), None),
    "minimum time and angle near 0, 180 or 360": lambda g: (g.uniform(-1, 1), abs(g.choice([0, math.pi, 2 * math.pi]) - 10 ** g.uniform(-9, -1)), int(g.choice([1, 2, 5, 300])), g.uniform(-14, -2)),
    "radii up to 1e8 apart": lambda g: (g.uniform(-8, 8), g.uniform(.01, 6.27), 0 if g.random() < .6 else int(g.integers(1, 6)), None),
}


def build(q):
    """r1, r2, tof, M, retrograde (doubles) from the parameters, or None."""
    lr, th, M, t, seed = q
    if not 0 < th < 2 * math.pi or abs(th - math.pi) < 1e-13:
        return None
    mp.mp.dps = 60
    rng = np.random.default_rng(seed)
    geo = hunt.geometry(1.0, 10 ** lr, mp.mpf(th), rng)
    if geo is None:
        return None
    r1, r2, retro, lw = geo
    lam, s, _, _, _ = hunt.lam_of(r1, r2, lw)
    if M and t is not None and t < 0:
        T = hunt.lancaster_Tmin(lam, M) * (1 + mp.mpf(10) ** t)
    elif M:
        T = mp.mpf((M * math.pi + 2) * (1 + 10 ** rng.uniform(-3, 1.5)))
    else:
        T = mp.mpf(10 ** (rng.uniform(-3, 4)))
    tof = float(T * mp.sqrt(s / 2) * s)
    return r1, r2, tof, M, retro, lw


def grade(p, digits=50, zs=None):
    r1, r2, tof, M, retro, lw = p
    V.DPS = mp.mp.dps = digits
    if zs:  # an ulp away from a solved problem
        uv = V.UV(r1, r2, tof, 1.0, lw)
        new = []
        for z, slope in zs:
            q = V._chord(lambda x: uv.t(x) - uv.tof, z, slope)
            if q is None:
                break
            new.append(q)
        if len(new) < len(zs):
            zs = None
        else:
            roots = new
    if not zs:
        roots, _, uv = V.uv_roots(r1, r2, tof, 1.0, M, long_way=lw)
    if len(roots) != (2 if M else 1):
        return None
    refs = [[float(v) for w in uv.velocities(z) for v in w] for z in roots]
    worst = (0.0, 0.0)
    for br, ref in zip(("short", "long") if M else ("long",), refs):
        try:
            v1, v2 = geelam.solve(r1, r2, tof, M=M, branch=br, retrograde=retro)
            s = geelam.sensitivities(r1, r2, tof, M=M, branch=br, retrograde=retro)
            est = float(geelam.error_estimate(r1, r2, tof, v1, v2, s[2]))
        except geelam.NoSolutionError:
            return None  # within rounding of the minimum time
        e = max(math.dist(v1, ref[:3]) / math.hypot(*ref[:3]), math.dist(v2, ref[3:]) / math.hypot(*ref[3:]))
        worst = max(worst, (e / est, e))
    return worst, roots, uv


def ratio(p, digits=50, zs=None):
    r = grade(p, digits, zs)
    if r and r[0][0] > 0.3 and digits < 150:
        r = grade(p, 150)
    return r


def ulps(p, g):
    r1, r2, tof, M, retro, lw = p
    y = np.array(r1 + r2 + [tof]); y = y + g.integers(-3, 4, 7) * np.spacing(y)
    q = [float(v) for v in y]
    h = np.cross(q[:3], q[3:6]); h0 = np.cross(r1, r2)
    return (q[:3], q[3:6], q[6], M, retro, lw) if h @ h0 > 0 and h[2] * h0[2] > 0 else None


def attack(a):
    name, seconds, seed, part = a
    g = np.random.default_rng([seed, part, len(name)])
    best, n, over, seen, t0 = [], 0, 0, [], time.time()
    while time.time() - t0 < seconds:
        if len(best) > 8 and g.random() < .6:
            q = list(best[int(g.integers(min(10, len(best))))][1])
            q[0] *= 1 + .02 * g.normal(); q[1] = q[1] + .03 * g.normal() * min(abs(q[1] - c) for c in (0, math.pi, 2 * math.pi))
            if q[3] is not None:
                q[3] += .2 * g.normal()
            if g.random() < .5:
                q[4] = int(g.integers(1 << 40))
        else:
            q = [*REGIMES[name](g), int(g.integers(1 << 40))]
        try:
            p = build(q)
            r = p and ratio(p)
        except (RuntimeError, geelam.GlamError, ZeroDivisionError):
            continue
        if not r:
            continue
        (top, err), roots, uv = r
        mp.mp.dps = 50
        slopes = []
        for z in roots:
            d = mp.mpf(10) ** -25 * (abs(z) + mp.mpf(10) ** -10)
            slopes.append((z, (uv.t(z + d) - uv.t(z - d)) / (2 * d)))
        worst = (top, err, p)
        seen.append(top)
        for _ in range(10):
            w = ulps(p, g)
            try:
                r = w and ratio(w, 50, slopes)
            except (RuntimeError, geelam.GlamError):
                continue
            if r:
                seen.append(r[0][0]); worst = max(worst, (*r[0], w), key=lambda x: x[0])
        best.append((worst[0], q, worst)); best.sort(key=lambda x: -x[0]); del best[40:]
    return name, np.array(seen), [b[2] for b in best[:5]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=60); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--parts", type=int, default=1); ap.add_argument("--csv"); ap.add_argument("--workers", type=int, default=7)
    a = ap.parse_args()
    with Pool(a.workers) as pool:
        out = pool.map(attack, [(k, a.seconds, a.seed, i) for i in range(a.parts) for k in REGIMES], chunksize=1)
    print("| regime | problems tried | median true error / estimate | 99.9 % | largest | its true error | above 1 |\n|---|---|---|---|---|---|---|")
    worst = []
    for k in REGIMES:
        s = np.concatenate([o[1] for o in out if o[0] == k]); b = max((w for o in out if o[0] == k for w in o[2]), key=lambda x: x[0])
        worst += [(k, *w) for o in out if o[0] == k for w in o[2]]
        print(f"| {k} | {len(s):,} | {np.median(s):.3f} | {np.quantile(s, .999):.2f} | {s.max():.2f} | {b[1]:.1e} | {(s > 1).sum()} |")
    if a.csv:
        with open(a.csv, "w") as f:
            w = csv.writer(f); w.writerow("regime,ratio,error,r1x,r1y,r1z,r2x,r2y,r2z,tof,M,retrograde".split(","))
            for k, r, e, p in sorted(worst, key=lambda x: -x[1]):
                w.writerow([k, f"{r:.3f}", f"{e:.2e}", *map(repr, p[0]), *map(repr, p[1]), repr(p[2]), p[3], int(p[4])])


if __name__ == "__main__":
    main()
