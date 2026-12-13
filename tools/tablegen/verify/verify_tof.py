"""Reproducible accuracy comparison of zero-revolution time-of-flight formulations.

Compares T(x; lambda) from (a) this work (include/glam/tof.hpp), (b) Izzo 2015 as
implemented in ESA kep3/pykep (Lancaster + Battin series + Lagrange switching),
(c) Gooding 1990 TLAMB, against an 80-digit mpmath evaluation of Izzo's
Eq. (18) with psi from Eq. (17).

The problem geometry defines sigma^2 = c/s exactly (a double); lambda is
derived from it (lambda = +-sqrt(1 - sigma^2)) in each formulation. The exact
reference uses the same double sigma^2 and computes lambda at 80 digits, i.e.
it solves the problem that the double inputs actually describe.

Usage: python verify_tof.py <tof_dump binary> [n_per_region]
"""
import subprocess
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 80


def exact(sig2, sgn, x):
    s2 = mp.mpf(sig2)
    lam = sgn * mp.sqrt(1 - s2)
    x = mp.mpf(x)
    E = (x - 1) * (x + 1)
    y = mp.sqrt(s2 + lam * lam * x * x)
    sr = mp.sqrt(abs(E))
    eta = y - lam * x
    if E < 0:
        psi = mp.atan2(sr * eta, x * y - lam * E)
        return (psi / sr - x + lam * y) / (-E)
    psi = mp.asinh(sr * eta)
    return (x - lam * y - psi / sr) / E


def regions(rng, n):
    """(name, list of (lambda, sigma2, x)) for each stress region."""
    def lam_of(sig):
        sgn = rng.choice([-1.0, 1.0], size=sig.shape)
        return sgn * np.sqrt(1 - sig * sig), sig * sig, sgn
    out = []
    sig = rng.uniform(0.1, 1.0, n); lam, s2, sg = lam_of(sig)
    out.append(("typical: sigma in [0.1,1], x in (-0.95, 3)", lam, s2, sg, rng.uniform(-0.95, 3.0, n)))
    sig = rng.uniform(0.1, 1.0, n); lam, s2, sg = lam_of(sig)
    out.append(("near-parabolic: |x-1| in [1e-10, 1e-2]", lam, s2, sg, 1 + rng.choice([-1, 1], n) * 10 ** rng.uniform(-10, -2, n)))
    sig = rng.uniform(0.1, 1.0, n); lam, s2, sg = lam_of(sig)
    out.append(("long TOF: 1+x in [1e-10, 1e-2]", lam, s2, sg, -1 + 10 ** rng.uniform(-10, -2, n)))
    sig = rng.uniform(0.1, 1.0, n); lam, s2, sg = lam_of(sig)
    out.append(("strongly hyperbolic: x in [3, 1e4]", lam, s2, sg, 10 ** rng.uniform(np.log10(3), 4, n)))
    sig = 10 ** rng.uniform(-8, -2, n); lam, s2, sg = lam_of(sig)
    out.append(("near-coincident endpoints: sigma in [1e-8,1e-2], x in (-0.95, 3)", lam, s2, sg, rng.uniform(-0.95, 3.0, n)))
    sig = 10 ** rng.uniform(-8, -2, n); lam, s2, sg = lam_of(sig)
    out.append(("near-coincident AND near-parabolic", lam, s2, sg, 1 + rng.choice([-1, 1], n) * 10 ** rng.uniform(-10, -2, n)))
    return out


def main():
    exe = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    rng = np.random.default_rng(20261126)
    rows = []
    print("| region | this work: median / max | Izzo 2015: median / max | Gooding 1990: median / max |")
    print("|---|---|---|---|")
    for name, lam, s2, sg, x in regions(rng, n):
        inp = "\n".join(f"{float(a)!r} {float(b)!r} {float(c)!r}" for a, b, c in zip(lam, s2, x))
        out = subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout.split("\n")
        errs = np.zeros((n, 3))
        for i in range(n):
            vals = [float(v) for v in out[i].split()]
            e = exact(float(s2[i]), float(sg[i]), float(x[i]))
            for j, v in enumerate(vals):
                errs[i, j] = float(abs((mp.mpf(v) - e) / e)) if np.isfinite(v) else np.inf
        cells = []
        for j in range(3):
            col = errs[:, j]
            fin = np.isfinite(col)
            mx = f"{col[fin].max():.1e}" if fin.any() else "n/a"
            extra = f" ({(~fin).sum()} non-finite)" if (~fin).any() else ""
            cells.append(f"{np.median(col):.1e} / {mx}{extra}")
        print(f"| {name} | " + " | ".join(cells) + " |")
        rows.append(errs)


if __name__ == "__main__":
    main()
