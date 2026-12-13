# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
"""Regression set for the defect found by validation/hunt.py (29 November 2026): zero-rev transfers
with nearly coincident endpoints on the short way (lambda -> +1, sigma below ~1e-4) and a time of
flight near the parabolic one (|x - 1| below ~1e-3). There Izzo's first derivative
3 T x - 2 + 2 lambda^3 x / y lost all its digits (2 - 2 lambda^3 x / y ~ sigma^2 is formed by
cancellation), the steps went the wrong way and the solver stopped at max_iter (ConvergenceError).
Fixed in tof_derivs (include/glam/glam.hpp).

  rows 0-7    the eight problems hunt.py reported (seed 20261129), mirrored to prograde where the
              original was retrograde (x -> -x, exact)
  rows 8-     random problems from the same region: sigma = 10^U(-7.5, -4), |x - 1| = 10^U(-11, -3)
              on both sides of the parabola, R1 = 10^U(-1, 1), R2 / R1 - 1 up to 0.9 sigma^2,
              random orientation, prograde. Placed with Lancaster's T(x) at 60 digits (placement only).

Output: data/acc_hunt_nearpar.bin in the format of the other zero-rev sets (int64 n, then n rows
r1, r2, tof, theta; mu = 1). References and conditioning floors are made as for every set:
  python src/bench/ref.py data/acc_hunt_nearpar.bin data/acc_hunt_nearpar.ref.bin
  python validation/condition.py zero data/acc_hunt_nearpar.bin data/acc_hunt_nearpar.cond.bin

Usage: python validation/make_hunt_regression.py [n_random=300]
"""
import math
import os
import struct
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hunt as H  # noqa: E402

G = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# (r1, r2, tof, retrograde) as reported by hunt.py (results/hunt/hunt_summary_20261129.txt)
FOUND = [
    ([0.27845824099263644, -0.17663599927453483, -0.089757753108657121], [0.27845824100422922, -0.17663599928140047, -0.0897577530829234], 1.2007419488602321e-11, 0),
    ([-0.60301740484783117, -0.62879783346272522, 1.0262237239272605], [-0.60301740485105326, -0.62879783341207274, 1.0262237238968954], 4.8523179602531526e-11, 1),
    ([4.8125372448448749, -0.31319618181976056, -0.28711154618884516], [4.8125372454235116, -0.31319618103674646, -0.28711154507409042], 2.3003663814137815e-09, 0),
    ([-0.24815573500955848, -0.017893487970162169, 0.31893744190163908], [-0.24815573500477262, -0.017893487970860943, 0.31893744190424922], 2.4716645505970982e-12, 0),
    ([-0.2948161936487747, -0.35989850883229729, 6.044665418602146], [-0.29481619366344725, -0.35989850887296415, 6.0446654185860318], 8.0329345862275041e-11, 0),
    ([0.012254052097237778, -0.048270681737410906, 0.16400750637043257], [0.012254052157916836, -0.048270681736382874, 0.16400750636585817], 1.7816585103323107e-11, 0),
    ([-1.1919523431239976, -0.67459518946293284, 0.78067516745698118], [-1.191952343135938, -0.67459518944523389, 0.78067516748546839], 3.1606567158234834e-11, 1),
    ([-0.53870720105314895, -0.35453376689185589, 0.21502353675399002], [-0.53870720105110503, -0.35453376688845245, 0.2150235367513634], 2.7752931047767061e-12, 1),
]


def theta_short(r1, r2):
    """Transfer angle in (0, pi) for a short-way, prograde (h_z > 0) problem."""
    h = np.cross(r1, r2)
    assert h[2] > 0
    return math.atan2(np.linalg.norm(h), float(np.dot(r1, r2)))


def main():
    n_random = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    rows = []
    for r1, r2, tof, retro in FOUND:
        if retro:
            r1 = [-r1[0], r1[1], r1[2]]; r2 = [-r2[0], r2[1], r2[2]]
        rows.append(r1 + r2 + [tof, theta_short(r1, r2)])
    rng = np.random.default_rng(20261129)
    while len(rows) < len(FOUND) + n_random:
        mp.mp.dps = 60
        sig = 10 ** rng.uniform(-7.5, -4)
        R1 = 10 ** rng.uniform(-1, 1)
        R2 = R1 * (1 + (1 if rng.random() < .5 else -1) * 0.9 * rng.random() * sig * sig)
        th = H.theta_for_sigma2(R1, R2, sig * sig, False)
        if th is None:
            continue
        g = H.geometry(R1, R2, th, rng)
        if g is None:
            continue
        r1, r2, retro, _ = g
        if retro:
            r1 = [-r1[0], r1[1], r1[2]]; r2 = [-r2[0], r2[1], r2[2]]
        lam, s, *_ = H.lam_of(r1, r2, False)
        dx = (1 if rng.random() < .5 else -1) * mp.mpf(10) ** rng.uniform(-11, -3)
        tof = float(H.lancaster_T(1 + dx, lam, 0) / (mp.sqrt(2 / s) / s))
        if not (tof > 0 and math.isfinite(tof)) or np.cross(r1, r2)[2] <= 0:
            continue
        rows.append(list(r1) + list(r2) + [tof, theta_short(r1, r2)])
    out = os.path.join(G, "data", "acc_hunt_nearpar.bin")
    with open(out, "wb") as f:
        f.write(struct.pack("<q", len(rows)))
        f.write(np.asarray(rows, dtype="<f8").tobytes())
    print(len(rows), "cases ->", out)


if __name__ == "__main__":
    main()
