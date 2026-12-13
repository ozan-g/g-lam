"""Large-scale validation of the first- and second-order sensitivities.

Reference: central finite differences, at 60 digits, of the independent universal-variable
Lambert solver in python/geelam/validate.py (no Lancaster/Izzo variables, no jets, nothing shared
with g-lam's implicit-function/jet derivatives). Step h = 1e-18 x scale: truncation error ~h^2
(1e-36) and rounding ~1e-60/h^2 (1e-24) are both far below double precision, and the step is far
smaller than the distance to any singular geometry in the sets (>= 1e-12 rad).

    J[j, i] = (v_j(y + h e_i) - v_j(y - h e_i)) / 2h
    H[j, i, i] = (v_j(y + h e_i) - 2 v_j(y) + v_j(y - h e_i)) / h^2
    H[j, i, k] = (v_j(y + h e_i + h e_k) - v_j(y + h e_i - h e_k) - v_j(y - h e_i + h e_k) + v_j(y - h e_i - h e_k)) / 4h^2

Problems come from the constructed families (geelam.validate.draw/construct/reference), with each
multi-revolution problem contributing both branches.

Usage:
  python validation/sens_validate.py build <family> <n> <seed> [workers]   -> data/val/sens_<family>.npz
  python validation/sens_validate.py grade <family> [ivlam_dump_binary]     -> summary (g-lam, ivLam2)
"""
import os
import subprocess
import sys
import time
from multiprocessing import Pool

import numpy as np

import geelam.validate as V

mp = V.mp
G = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(G, "data", "val")
DPS = 60


def polish(y, long_way, M, z0, increasing, dF=None):
    """Velocities (mp) of the root of the UV equation near z0 for inputs y (7 mp numbers).
    With dF (= dt/dz at the base root) a chord-Newton iteration is used: the perturbed roots lie
    within ~1e-18 relative of z0, so each step gains ~18 digits. Falls back to bracketing."""
    uv = V.UV(y[0:3], y[3:6], y[6], 1, long_way)
    F = lambda z: uv.t(z) - uv.tof  # noqa: E731
    z = None
    if dF is not None:
        zz = z0
        for _ in range(8):
            step = F(zz) / dF
            zz -= step
            if abs(step) <= mp.mpf(10) ** -(DPS - 4) * (abs(zz) + mp.mpf(10) ** -30):
                z = zz
                break
    if z is None:
        lo, hi = ((2 * mp.pi * M) ** 2, (2 * mp.pi * (M + 1)) ** 2) if M else (-mp.inf, 4 * mp.pi ** 2)
        a, b, fa, fb = V._bracket(F, z0, lo, hi, increasing)
        z = a if a == b else V._illinois(F, a, b, fa, fb, mp.mpf(10) ** -(DPS - 6))
    v1, v2 = uv.velocities(z)
    return v1 + v2, z


def derivs(y0, long_way, M, z0):
    """Reference (v, J, H) at y0 for the root near z0."""
    y0 = [mp.mpf(x) for x in y0]
    d = mp.mpf(10) ** -25 * (abs(z0) + mp.mpf(10) ** -10)
    uv = V.UV(y0[0:3], y0[3:6], y0[6], 1, long_way)
    inc = True if M == 0 else (uv.t(z0 + d) > uv.t(z0 - d))
    R = mp.sqrt(sum(x * x for x in y0[0:3]))
    h = [mp.mpf(10) ** -18 * (R if i < 6 else y0[6]) for i in range(7)]
    f0, z0 = polish(y0, long_way, M, z0, inc)
    dd = mp.mpf(10) ** -25 * (abs(z0) + mp.mpf(10) ** -10)
    dF = (uv.t(z0 + dd) - uv.t(z0 - dd)) / (2 * dd)
    cache = {}

    def f(shifts):
        key = tuple(sorted(shifts.items()))
        if key not in cache:
            y = list(y0)
            for i, s in shifts.items():
                y[i] += s * h[i]
            cache[key] = polish(y, long_way, M, z0, inc, dF)[0]
        return cache[key]

    J = [[None] * 7 for _ in range(6)]
    H = [[[None] * 7 for _ in range(7)] for _ in range(6)]
    for i in range(7):
        fp, fm = f({i: 1}), f({i: -1})
        for j in range(6):
            J[j][i] = (fp[j] - fm[j]) / (2 * h[i])
            H[j][i][i] = (fp[j] - 2 * f0[j] + fm[j]) / h[i] ** 2
    for i in range(7):
        for k in range(i + 1, 7):
            pp, pm, mp_, mm = f({i: 1, k: 1}), f({i: 1, k: -1}), f({i: -1, k: 1}), f({i: -1, k: -1})
            for j in range(6):
                H[j][i][k] = H[j][k][i] = (pp[j] - pm[j] - mp_[j] + mm[j]) / (4 * h[i] * h[k])
    to = lambda a: np.array(a, dtype=float)  # noqa: E731
    return to([float(x) for x in f0]), to([[float(x) for x in r] for r in J]), \
        to([[[float(x) for x in c] for c in r] for r in H])


def one(args):
    fam, seed, i = args
    c = V.make_case((fam, seed, i, False))   # sets the working precision to V.DPS (50 digits)
    if c is None:
        return None
    mp.mp.dps = DPS                           # the differences below need 60 digits
    y0 = c["r1"] + c["r2"] + [c["tof"]]
    out = []
    for k, zs in enumerate(c["z"]):
        try:
            v, J, H = derivs(y0, c["long_way"], c["M"], mp.mpf(zs))
        except (RuntimeError, ZeroDivisionError):
            return None
        br = 0 if c["M"] == 0 else (-1 if k == 0 else 1)   # references are ordered short, long
        out.append((np.array(y0 + [c["M"], br]), v, J, H))
    return out


def build(fam, n, seed, workers):
    os.makedirs(OUT, exist_ok=True)
    rows = []
    t0 = time.time()
    with Pool(workers) as pool:
        i = 0
        while len(rows) < n:
            batch = [(fam, seed, j) for j in range(i, i + n - len(rows) + 16)]
            i += len(batch)
            for r in pool.imap_unordered(one, batch, chunksize=8):
                if r is not None:
                    rows.extend(r)
    rows = rows[:n]
    np.savez(f"{OUT}/sens_{fam}.npz", y=np.array([r[0] for r in rows]), v=np.array([r[1] for r in rows]),
             J=np.array([r[2] for r in rows]), H=np.array([r[3] for r in rows]))
    print(f"sens_{fam}: {len(rows)} solutions with reference J and H, {time.time() - t0:.0f} s")


def rel(A, B, axes):
    return np.abs(A - B).max(axis=axes) / np.abs(B).max(axis=axes)


def grade(fam, ivlam=None):
    import geelam
    d = np.load(f"{OUT}/sens_{fam}.npz")
    y, Jr, Hr = d["y"], d["J"], d["H"]
    n = len(y)
    eJ = np.full(n, np.inf); eH = np.full(n, np.inf)
    for M in np.unique(y[:, 7]):
        for br in (-1, 0, 1):
            idx = np.nonzero((y[:, 7] == M) & (y[:, 8] == br))[0]
            if len(idx) == 0:
                continue
            v1, v2, J, H, st = geelam.sensitivities(y[idx, 0:3], y[idx, 3:6], y[idx, 6], M=int(M),
                                                  branch="short" if br < 0 else "long", order=2)
            ok = st == 0
            eJ[idx[ok]] = rel(J[ok], Jr[idx[ok]], (1, 2))
            eH[idx[ok]] = rel(H[ok], Hr[idx[ok]], (1, 2, 3))
    q = lambda e, p: np.quantile(e[np.isfinite(e)], p)  # noqa: E731
    line = lambda name, a, b: print(f"  {name:7s} J: median {q(a, .5):.1e} p99.9 {q(a, .999):.1e} max {q(a, 1):.1e} | "  # noqa: E731
                                    f"H: median {q(b, .5):.1e} p99.9 {q(b, .999):.1e} max {q(b, 1):.1e} | "
                                    f"failed {int((~np.isfinite(a)).sum())}")
    print(f"sens_{fam}: {n} solutions (error = max |entry error| / max |entry|, per solution)")
    line("g-lam", eJ, eH)
    if ivlam:
        lines = "".join(f"{' '.join(repr(float(x)) for x in r[:7])} {int(r[7])} {int(r[8])}\n" for r in y)
        # ivLam prints its own status messages on stdout: keep only the record lines
        out = [l for l in subprocess.run([ivlam], input=lines, capture_output=True, text=True).stdout.split("\n")
               if l[:2] in ("0 ", "1 ")]
        assert len(out) == n, f"expected {n} ivLam records, got {len(out)}"
        iJ = np.full(n, np.inf); iH = np.full(n, np.inf)
        for k, l in enumerate(out[:n]):
            w = l.split()
            if not w or w[0] != "1":
                continue
            a = np.array([float(x) for x in w[1:]])
            J, H = a[6:48].reshape(6, 7), a[48:342].reshape(6, 7, 7)
            iJ[k] = rel(J, Jr[k], (0, 1)); iH[k] = rel(H, Hr[k], (0, 1, 2))
        line("ivLam2", iJ, iH)
        np.savez(f"{OUT}/sens_{fam}_errors.npz", glam_J=eJ, glam_H=eH, ivlam_J=iJ, ivlam_H=iH)
    else:
        np.savez(f"{OUT}/sens_{fam}_errors.npz", glam_J=eJ, glam_H=eH)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else None)
    else:
        grade(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
