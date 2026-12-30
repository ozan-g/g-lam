# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""First and second derivatives where an optimiser could be misled: next to the minimum time, at 0, 180 and 360 degrees, for
r1 close to r2, at the parabola and on both sides of the table boundaries (docs/sensitivities.md).

Reference: central differences of a 160-digit solution (validation/sens_extreme.py). Errors are taken block by block, (v1, v2) by
(r1, r2, tof) and the same again for H, relative to the block, so that a wrong small entry cannot hide behind a large one.
For H also weighted: every block times the size of the steps it is multiplied by (the shorter of the radius and the chord; the time
of flight), relative to the largest such product. That is the error of the second-order term of a Taylor or Newton step.
Where an error is above 1e-12 the floor is computed too: how far the exact derivative itself moves when all inputs move by one
unit in the last place (the larger of two random draws). A defect is an error above 1e-9 and above 100 floors,
for J by block and for H weighted.

    python validation/attack_derivatives.py [--seconds 55] [--edges cases.csv] [--seed 1] [--csv worst.csv]
    python validation/attack_derivatives.py --write-tests tests/data/sens_attack.csv --edges cases.csv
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
import sens_extreme as S  # noqa: E402

B = (slice(0, 3), slice(3, 6), slice(6, 7))
O = (slice(0, 3), slice(3, 6))
nrm = np.linalg.norm


def place(ratio, th, g, M, T):
    """y = (r1, r2, tof), prograde; T(lam, s) gives the scaled time of flight."""
    q = np.linalg.qr(g.normal(size=(3, 3)))[0]; u, w = q[:, 0], q[:, 1]
    if np.cross(u, w)[2] < 0:
        w = -w
    r1 = [float(v) for v in u]
    r2 = [float(mp.mpf(ratio) * (mp.cos(th) * mp.mpf(a) + mp.sin(th) * mp.mpf(b))) for a, b in zip(u, w)]
    lw = r1[0] * r2[1] - r1[1] * r2[0] < 0
    lam, s, _, _, c = hunt.lam_of(r1, r2, lw)
    return r1 + r2 + [float(T(lam, c / s) * mp.sqrt(s / 2) * s)]


def ordinary(M, g):
    return (lambda lam, s2: mp.mpf(10 ** g.uniform(-1.5, 1.5))) if M == 0 else (lambda lam, s2: mp.mpf((M * math.pi + 2) * (1 + 10 ** g.uniform(-2, 1))))


def rev(g):
    return int(g.choice([0, 0, 1, 2, 3, 20]))


def near(c):
    def f(g):
        M = rev(g)
        e = 10 ** g.uniform(-9, -1)
        th = {0: e, 180: math.pi + g.choice([-1, 1]) * e, 360: 2 * math.pi - e}[c]
        return place(10 ** g.uniform(-1, 1), th, g, M, ordinary(M, g)), M
    return f


def tmin(lo, hi):
    def f(g):
        M = int(g.choice([1, 2, 3, 20, 1000])); d = mp.mpf(10) ** g.uniform(lo, hi)
        return place(10 ** g.uniform(-1, 1), g.uniform(.1, 6.18), g, M, lambda lam, s2: hunt.lancaster_Tmin(lam, M) * (1 + d)), M
    return f


def close(lo, hi):
    def f(g):
        M = rev(g)
        c = 10 ** g.uniform(lo, hi); a = g.uniform(0, 2 * math.pi)
        T = ordinary(M, g)
        scale = g.random() < .5 and M == 0
        return place(1 + c * math.cos(a), abs(c * math.sin(a)) if math.sin(a) > 0 else 2 * math.pi - abs(c * math.sin(a)), g, M,
                     (lambda lam, s2: T(lam, s2) * s2) if scale else T), M
    return f


def parabola(g):
    e = g.choice([-1, 1]) * 10 ** g.uniform(-14, -1.5)
    return place(10 ** g.uniform(-1, 1), g.uniform(.05, 6.23), g, 0, lambda lam, s2: mp.mpf(2) / 3 * (1 - lam ** 3) * (1 + mp.mpf(float(e)))), 0


def long_flight(g):
    M = rev(g)
    return place(10 ** g.uniform(-1, 1), g.uniform(.1, 6.18), g, M, lambda lam, s2: mp.mpf(10) ** g.uniform(4, 22)), M


FAMILIES = {
    "minimum time, 1e-2 to 1e-5 above": tmin(-5, -2), "minimum time, 1e-5 to 1e-10 above": tmin(-10, -5),
    "transfer angle near 0": near(0), "transfer angle near 180": near(180), "transfer angle near 360": near(360),
    "r1 close to r2, 1e-1 to 1e-4": close(-4, -1), "r1 close to r2, 1e-4 to 1e-8": close(-8, -4), "parabola": parabola, "time of flight 1e4 to 1e22": long_flight,
}
EDGE = "table boundaries, both sides"


def errors(o, r, y):
    """largest block error of v, J, H, and the weighted error of H; o, r: (v, J, H)."""
    ev = max(nrm(o[0][q] - r[0][q]) / nrm(r[0][q]) for q in O)
    eJ = max(nrm(o[1][q][:, b] - r[1][q][:, b]) / nrm(r[1][q][:, b]) for q in O for b in B)
    eH = max(nrm(o[2][q][:, b][:, :, c] - r[2][q][:, b][:, :, c]) / nrm(r[2][q][:, b][:, :, c]) for q in O for b in B for c in B)
    c = math.dist(y[:3], y[3:6]); L = [min(math.hypot(*y[:3]), c)] * 3 + [min(math.hypot(*y[3:6]), c)] * 3 + [y[6]]
    W = np.outer(L, L)
    return ev, eJ, eH, max(nrm((o[2][q] - r[2][q]) * W) / nrm(r[2][q] * W) for q in O)


def one(y, M, br, g, full=False):
    r = S.reference((y, M, br, True))
    if r is None:
        return None
    o = geelam.sensitivities(y[:3], y[3:6], y[6], M=M, branch=br, order=2)
    e = errors((np.concatenate(o[:2]), o[2], o[3]), r, y)
    fl = (math.nan,) * 3
    if full or not (e[1] < 1e-12 and e[2] < 1e-12):
        fl = (0.0,) * 3
        for _ in range(2):
            a = np.array(y); p = [float(v) for v in a + g.choice([-1, 1], 7) * np.spacing(a)]
            q = S.reference((p, M, br, True))
            if q is None:
                fl = (math.inf,) * 3; break
            f = errors(q, r, y); fl = tuple(max(a, b) for a, b in zip(fl, f[1:]))
    if full:  # tolerances of the C++ test: 100 floors, at least 1e-12
        t = [max(1e-12, 100 * f) for f in (fl[0], fl[2])]
        return y, M, br, t, r
    return (*e, *fl)


def work(a):
    name, seconds, seed, part, rows = a
    g = np.random.default_rng([seed, part, len(name), sum(map(ord, name))])
    out, skipped, t0, i = [], 0, time.time(), 0
    while time.time() - t0 < seconds and (rows is None or i < len(rows)):
        i += 1
        mp.mp.dps = 90
        if rows is None:
            y, M = FAMILIES[name](g); br = "short" if M and g.random() < .5 else "long"
        else:
            r = rows[i - 1]; y = [float(v) for v in r[4:11]]; M = int(r[2]); br = "short" if r[3] == "-1" else "long"
        try:
            e = one(y, M, br, g)
        except geelam.GlamError as ex:
            e = (math.inf,) * 4 + (0.0,) * 3; print("solver error", type(ex).__name__, y, M, br, flush=True)
        if e is None:
            skipped += 1
        else:
            out.append((e, y, M, br))
    return name, out, skipped


def test_rows(a):
    """a few problems of one family, with everything the C++ test needs."""
    k, name, rows = a
    g = np.random.default_rng([99, k])
    out = []
    while len(out) < 4:
        mp.mp.dps = 90
        if rows is None:
            y, M = FAMILIES[name](g); br = "short" if M and g.random() < .5 else "long"
        else:
            r = rows.pop(); y = [float(v) for v in r[4:11]]; M = int(r[2]); br = "short" if r[3] == "-1" else "long"
        e = one(y, M, br, g, True)
        if e and max(e[3]) < 1e-6:
            v = [*e[0], *e[4][0], *e[4][1].ravel(), *(e[4][2][j, i, q] for j in range(6) for i in range(7) for q in range(i, 7))]
            out.append(f"{k},{M},{1 if br == 'long' else -1},{e[3][0]:.2e},{e[3][1]:.2e}," + ",".join(("%.17g" if n < 7 else "%.14g") % x for n, x in enumerate(v)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=35); ap.add_argument("--seed", type=int, default=1); ap.add_argument("--edges"); ap.add_argument("--csv")
    ap.add_argument("--workers", type=int, default=7); ap.add_argument("--parts", type=int, default=1); ap.add_argument("--write-tests")
    a = ap.parse_args()
    if a.write_tests:
        ed = [r for r in csv.reader(open(a.edges)) if r[0] in ("tlong", "tshort", "lambda", "tmin", "seam") and r[1] != "far"]
        np.random.default_rng(5).shuffle(ed)
        jobs = [(i, k, None) for i, k in enumerate(FAMILIES)] + [(9 + i, EDGE, [r for r in ed if r[0] == k]) for i, k in enumerate(("tlong", "tshort", "lambda", "tmin", "seam"))]
        with Pool(a.workers) as p, open(a.write_tests, "w") as f:
            f.write("# family,M,branch,tolerance J,tolerance H,r1,r2,tof,v1,v2,J (6x7),H (6 x upper triangle of 7x7); mu = 1, prograde; validation/attack_derivatives.py\n")
            f.writelines(line + "\n" for o in p.imap(test_rows, jobs, chunksize=1) for line in o)
        return
    jobs = [(k, a.seconds * a.workers / (len(FAMILIES) + 1) / a.parts, a.seed, i, None) for i in range(a.parts) for k in FAMILIES]
    if a.edges:
        rows = [r for r in csv.reader(open(a.edges)) if r[0] not in ("plain",) and r[1] != "far"]
        np.random.default_rng(a.seed).shuffle(rows)
        jobs += [(EDGE, jobs[0][1], a.seed, i, rows[i::a.parts]) for i in range(a.parts)]
    with Pool(a.workers) as p:
        res = p.map(work, jobs, chunksize=1)
    print("| where | solutions | J by block: median / largest | of its floor | H weighted: median / largest | of its floor | H by block: median / largest | defects |\n|---|---|---|---|---|---|---|---|")
    worst = []
    for k in [*FAMILIES, EDGE]:
        e = [x for r in res if r[0] == k for x in r[1]]
        if not e:
            continue
        v = np.array([x[0] for x in e]); fj = v[:, 1] / v[:, 4]; fh = v[:, 3] / v[:, 6]
        bad = ((v[:, 1] > 1e-9) & (fj > 100)) | ((v[:, 3] > 1e-9) & (fh > 100)) | ~np.isfinite(v[:, 3])
        mx = lambda z: f"{np.nanmax(z):.1f}" if np.isfinite(z).any() else "—"  # noqa: E731
        ml = lambda i: f"{np.median(v[:, i]):.1e} / {v[:, i].max():.1e}"  # noqa: E731
        print(f"| {k} | {len(e):,} | {ml(1)} | {mx(fj)} | {ml(3)} | {mx(fh)} | {ml(2)} | {bad.sum()} |")
        worst += [(k, *x[0], *x[1], x[2], x[3]) for x in sorted(e, key=lambda x: -max(x[0][1], x[0][3]))[:20]]
    print("\nwithout a solution or a converged reference:", sum(r[2] for r in res))
    if a.csv:
        with open(a.csv, "w") as f:
            w = csv.writer(f); w.writerow("where,err_v,err_J,err_H,err_Hw,floor_J,floor_H,floor_Hw,r1x,r1y,r1z,r2x,r2y,r2z,tof,M,branch".split(",")); w.writerows(worst)


if __name__ == "__main__":
    main()
