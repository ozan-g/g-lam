# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""Graded scan of the corner where validation/hunt.py found its defect: zero-rev transfers with
nearly coincident endpoints, sigma = 10^U(-7.5, -1.5), time of flight near the parabolic one,
|x - 1| = 10^U(-11.5, -2.5) on both sides, both lambda signs (short and long way), random
orientation (about half retrograde). Placed with Lancaster's T(x) at 60 digits; graded like
hunt.py against the 50-digit universal-variable reference (fail: unsolved or err > max(1e-8,
10 kappa); digit loss: err / kappa > 100 and err > 1e-14). Problem i depends only on i.

The pre-fix file results/hunt/nearpar_tinychord_scan_20261129.txt came from an earlier, ungraded
version of this script (solved or not, other seeds); results/hunt/hunt_fix_verification_20261129.txt
has the graded runs before and after the fix.

Usage: python validation/hunt_scan_nearpar.py [n=30000]   (8 workers; about 10 min for 30,000)
"""
import math, os, sys
import numpy as np, mpmath as mp
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import hunt as H  # noqa: E402
from geelam import validate as V
import geelam
def one(i):
    rng = np.random.default_rng([7, i]); mp.mp.dps = 60
    ls = rng.uniform(-7.5, -1.5); sig = 10 ** ls; lw = rng.random() < 0.5
    R1 = 10 ** rng.uniform(-1, 1); R2 = R1 * (1 + (1 if rng.random() < .5 else -1) * 0.9 * rng.random() * sig * sig)
    th = H.theta_for_sigma2(R1, R2, sig * sig, lw)
    if th is None: return None
    g = H.geometry(R1, R2, th, rng)
    if g is None: return None
    r1, r2, retro, lw = g
    lam, s, *_ = H.lam_of(r1, r2, lw)
    ld = rng.uniform(-11.5, -2.5); sgn = 1 if rng.random() < .5 else -1
    T = H.lancaster_T(1 + sgn * mp.mpf(10) ** ld, lam, 0); tof = float(T / (mp.sqrt(2 / s) / s))
    mp.mp.dps = V.DPS
    try:
        zs, _, uv = V.uv_roots(r1, r2, tof, 1.0, 0, long_way=lw)
    except Exception: return None
    if len(zs) != 1: return None
    a, b = uv.velocities(zs[0]); ref = [float(v) for v in list(a) + list(b)]
    kap = V.conditioning(r1, r2, tof, lw, 0, zs, [ref])
    try:
        v1, v2 = geelam.solve(r1, r2, tof, retrograde=retro)
        err = max(math.dist(v1, ref[:3]) / math.hypot(*ref[:3]), math.dist(v2, ref[3:]) / math.hypot(*ref[3:]))
    except Exception: err = math.inf
    return (int(math.floor(ls)), "lam+" if lam > 0 else "lam-", err, kap)
if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 30000
    with Pool(8) as p: res = [r for r in p.map(one, range(n), chunksize=20) if r]
    tab = {}
    for ls, sg, err, kap in res:
        a = tab.setdefault((ls, sg), [0, 0, 0, 0.0]); a[0] += 1
        a[1] += err > max(1e-8, 10 * kap); a[2] += (err / max(kap, 2.2e-16) > 100 and err > 1e-14)
        a[3] = max(a[3], err / max(kap, 2.2e-16))
    print("graded", len(res), "fail", sum(v[1] for v in tab.values()), "digitloss", sum(v[2] for v in tab.values()))
    for k in sorted(tab): print(f"log10 sigma {k[0]}..{k[0]+1} {k[1]}: n={tab[k][0]} fail={tab[k][1]} digitloss={tab[k][2]} worst err/kappa={tab[k][3]:.2f}")
