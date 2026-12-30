# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""Accuracy on the two sides of every boundary of the solution tables (docs/generalisation.md section 3).

The problems come from validation/v21/edge_cases.cpp. Each is solved at 50 digits by the universal-variable reference of
geelam.validate, which shares nothing with g-lam; suspected failures are graded again at 150 digits.

    python validation/table_edges.py cases.csv [--csv out.csv]                 table of errors
    python validation/table_edges.py cases.csv --write-tests tests/data/table_edges.csv [--per-kind 12]
"""
import argparse
import csv
import math
import os
import sys
from multiprocessing import Pool

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geelam  # noqa: E402
import hunt  # noqa: E402
from geelam import validate as V  # noqa: E402

ORDER = ["plain in", "seam a", "seam b", "tlong in", "tlong out", "tlong far", "tshort in", "tshort out", "tshort far", "lambda in", "lambda out",
         "lambda far", "tmin in", "tmin out", "tmin far"]


def one(row):
    kind, side, M = row[0], row[1], int(row[2])
    q = [float(v) for v in row[4:11]]
    r1, r2, tof = q[:3], q[3:6], q[6]
    for digits in (50, 150, 400):
        V.DPS = mp.mp.dps = digits
        zs, lw, uv = V.uv_roots(r1, r2, tof, 1.0, M)
        if M and not zs:  # the minimum time was passed with the boundary: g-lam must say so on both branches
            said = 0
            for br in ("short", "long"):
                try:
                    geelam.solve(r1, r2, tof, M=M, branch=br)
                except geelam.NoSolutionError:
                    said += 1
            return kind + " " + side, M, (math.nan, math.nan, 0.0, False, "none" if said == 2 else "existence"), row, None
        refs = [[float(v) for w in uv.velocities(z) for v in w] for z in zs]
        kappa = V.conditioning(r1, r2, tof, lw, M, zs, refs)
        err, status, bits, ratio = hunt.run_glam(r1, r2, tof, M, False, refs)
        if status == "ok" and err <= max(1e-13, 10 * kappa) and ratio < 0.5:
            break
    return kind + " " + side, M, (err, kappa, ratio, bits, status), row, refs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cases"); ap.add_argument("--csv"); ap.add_argument("--write-tests"); ap.add_argument("--per-kind", type=int, default=12)
    a = ap.parse_args()
    rows = list(csv.reader(open(a.cases)))
    if a.write_tests:
        n, keep = {}, []
        for r in rows:
            k = (r[0], r[1], r[2] == "0")
            n[k] = n.get(k, 0) + 1
            if n[k] <= a.per_kind:
                keep.append(r)
        rows = keep
    with Pool(max(1, (os.cpu_count() or 2) - 1)) as p:
        out = p.map(one, rows, chunksize=16)
    if a.write_tests:
        with open(a.write_tests, "w") as f:
            f.write("# kind,side,M,branch,r1,r2,tof,v1,v2 (M >= 1: short-period, then long-period); mu = 1, prograde; validation/table_edges.py\n")
            for k, M, g, r, refs in out:
                if refs:
                    f.write(",".join(r + ["%.17g" % v for w in refs for v in w]) + "\n")
        return
    by = {}
    for k, M, g, r, refs in out:
        by.setdefault((k, M > 0), []).append(g)
    print("| boundary | problems | median error | largest | largest, of κ | largest, of the estimate | failures | batch differs |\n|---|---|---|---|---|---|---|---|")
    for k in ORDER:
        for m in (False, True):
            g = by.get((k, m))
            if g:
                none = sum(x[4] == "none" for x in g)
                ok = [x for x in g if x[0] == x[0]]
                e = np.array([x[0] for x in ok]); kap = np.array([max(x[1], hunt.EPS) for x in ok])
                bad = sum(x[4] != "ok" or not x[0] <= max(1e-8, 10 * x[1]) for x in ok) + len(g) - len(ok) - none
                print(f"| {k}, {'M ≥ 1' if m else 'M = 0'} | {len(g):,}{f' ({none} without a solution)' if none else ''} | {np.median(e):.1e} | {e.max():.1e} | {(e / kap).max():.1f} | {max(x[2] for x in ok):.2f} | {bad} | "
                      f"{sum(bool(x[3]) for x in ok)} |")
    if a.csv:
        with open(a.csv, "w") as f:
            for k, M, g, r, refs in out:
                f.write(",".join([k, str(M)] + [str(v) for v in g] + r[3:]) + "\n")


if __name__ == "__main__":
    main()
