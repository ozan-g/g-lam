"""Tables for the two multi-revolution branch roots.

With x_M the minimum of T(x) for M revolutions and T_min = T(x_M), define
    v = sqrt(1 - T_min/T*) in [0, 1),   u = (T_min/T*)^(2/3) = (1 - v^2)^(2/3)
and the normalised targets
    left root, short-period (x < x_M):  A_L = (1 + x) / ((1 + x_M) u)
    right root, long-period (x > x_M):  A_R = (1 - x) / ((1 - x_M) u)
Both tend to 1 as v -> 0, and to finite limits as T* -> infinity. Numerically they
depend only weakly on lambda and on mu = 1/M (see docs). Each is fitted by
piecewise tensor Chebyshev polynomials (stored in monomial form on the local cell
[-1,1]^3) over lambda in [-0.99, 0.99], mu in (0, 1], v in [0, VMAX]. Outside that
range the solver falls back to analytic guesses.

Usage: python gen_branch_table.py <out.hpp>
"""
import itertools
import sys
from multiprocessing import Pool

import numpy as np
from numpy.polynomial import polynomial as Pn
from scipy.optimize import brentq

DEG = (3, 2, 4)
# lambda coordinate p, as in the other tables: bands 0 = inner (p = lambda, |lambda| <= 0.8),
# 1 = outer+ (p = sigma, lambda > 0.8), 2 = outer- (p = sigma, lambda < -0.8)
P_E = {0: [-0.8, -0.4, 0.0, 0.4, 0.8], 1: [0.03, 0.15, 0.35, 0.6], 2: [0.03, 0.15, 0.35, 0.6]}
LAM_OF = {0: lambda p: p, 1: lambda p: np.sqrt(1 - p * p), 2: lambda p: -np.sqrt(1 - p * p)}
NPC = 4  # padded cells per band
MU_E = [0.0, 0.1, 0.34, 1.0]
V_E = [0.0, 0.5, 0.85, 0.97]


def T(x, lam, M):
    s2 = 1 - lam * lam
    E = x * x - 1
    y = np.sqrt(s2 + lam * lam * x * x)
    sr = np.sqrt(-E)
    psi = np.arctan2(sr * (y - lam * x), x * y - lam * E)
    return ((psi + M * np.pi) / sr - x + lam * y) / (-E)


def xmin(lam, M):
    s2 = 1 - lam * lam
    f = lambda x: 3 * T(x, lam, M) * x - 2 + 2 * lam ** 3 * x / np.sqrt(s2 + lam * lam * x * x)
    return brentq(f, -0.9999, 0.9999, xtol=1e-16, rtol=1e-15, maxiter=300)


def targets(args):
    lam, mu, v = args
    mu = max(mu, 1e-6)
    v = max(v, 1e-4)
    M = 1.0 / mu
    xm = xmin(lam, M)
    Tm = T(xm, lam, M)
    Tt = Tm / (1 - v * v)
    u = (1 - v * v) ** (2 / 3)
    xl = brentq(lambda x: T(x, lam, M) - Tt, -1 + 1e-15, xm, xtol=1e-16, rtol=1e-15, maxiter=300)
    xr = brentq(lambda x: T(x, lam, M) - Tt, xm, 1 - 1e-15, xtol=1e-16, rtol=1e-15, maxiter=300)
    return (1 + xl) / ((1 + xm) * u), (1 - xr) / ((1 - xm) * u)


def cheb_nodes(n):
    return np.cos(np.pi * (np.arange(n) + 0.5) / n)


def cell_list():
    out = []
    for band in (0, 1, 2):
        for i in range(len(P_E[band]) - 1):
            for j in range(len(MU_E) - 1):
                for k in range(len(V_E) - 1):
                    out.append((band, i, j, k))
    return out


def cell_flat(band, i, j, k):
    return ((band * NPC + i) * (len(MU_E) - 1) + j) * (len(V_E) - 1) + k


def locate(lam):
    if abs(lam) <= 0.8:
        band, p = 0, lam
    else:
        band, p = (1 if lam > 0 else 2), np.sqrt(1 - lam * lam)
    E = P_E[band]
    i = int(min(max(np.searchsorted(E, p, side="right") - 1, 0), len(E) - 2))
    return band, i, p


def main():
    out = sys.argv[1]
    dl, dm, dv = DEG
    nl, nm, nv = dl + 2, dm + 2, dv + 2
    cells = cell_list()
    jobs, meta = [], []
    for (band, i, j, k) in cells:
        E = P_E[band]
        for a, b, c in itertools.product(cheb_nodes(nl), cheb_nodes(nm), cheb_nodes(nv)):
            p = (E[i] + E[i + 1]) / 2 + (E[i + 1] - E[i]) / 2 * a
            mu = (MU_E[j] + MU_E[j + 1]) / 2 + (MU_E[j + 1] - MU_E[j]) / 2 * b
            v = (V_E[k] + V_E[k + 1]) / 2 + (V_E[k + 1] - V_E[k]) / 2 * c
            jobs.append((float(LAM_OF[band](p)), mu, v)); meta.append((cell_flat(band, i, j, k), a, b, c))
    with Pool() as P:
        vals = np.array(P.map(targets, jobs, chunksize=64))
    meta = np.array(meta)
    ncoef = (dl + 1) * (dm + 1) * (dv + 1)
    nflat = 3 * NPC * (len(MU_E) - 1) * (len(V_E) - 1)
    coefL = np.zeros((nflat, ncoef)); coefR = np.zeros((nflat, ncoef))
    for (band, i, j, k) in cells:
        f = cell_flat(band, i, j, k)
        m = meta[:, 0] == f
        V = Pn.polyvander3d(meta[m, 1], meta[m, 2], meta[m, 3], [dl, dm, dv])
        coefL[f] = np.linalg.lstsq(V, vals[m, 0], rcond=None)[0]
        coefR[f] = np.linalg.lstsq(V, vals[m, 1], rcond=None)[0]
    coefL = coefL.astype(np.float32).astype(np.float64); coefR = coefR.astype(np.float32).astype(np.float64)
    rng = np.random.default_rng(1)
    test = []
    while len(test) < 1500:
        lam = rng.uniform(-1, 1)
        if np.sqrt(1 - lam * lam) < 0.03:
            continue
        test.append((lam, rng.uniform(1e-4, 1.0), rng.uniform(0.0, V_E[-1])))
    with Pool() as P:
        tv = np.array(P.map(targets, test, chunksize=32))
    eL, eR = [], []
    for (lam, mu, v), (aL, aR) in zip(test, tv):
        band, i, p = locate(lam)
        E = P_E[band]
        j = min(np.searchsorted(MU_E, mu, side="right") - 1, len(MU_E) - 2)
        k = min(np.searchsorted(V_E, v, side="right") - 1, len(V_E) - 2)
        loc = [(2 * p - (E[i] + E[i + 1])) / (E[i + 1] - E[i]), (2 * mu - (MU_E[j] + MU_E[j + 1])) / (MU_E[j + 1] - MU_E[j]),
               (2 * v - (V_E[k] + V_E[k + 1])) / (V_E[k + 1] - V_E[k])]
        Vt = Pn.polyvander3d(*[np.array([w]) for w in loc], [dl, dm, dv])
        f = cell_flat(band, i, j, k)
        eL.append(abs((Vt @ coefL[f])[0] / aL - 1)); eR.append(abs((Vt @ coefR[f])[0] / aR - 1))
    eL, eR = np.array(eL), np.array(eR)
    msg = (f"validation (1500 pts, sigma >= 0.03): long max {eL.max():.1e} p99 {np.quantile(eL, .99):.1e} med {np.median(eL):.1e}; "
           f"short max {eR.max():.1e} p99 {np.quantile(eR, .99):.1e} med {np.median(eR):.1e}")
    print(msg)

    def arr(name, e):
        e = list(e) + [e[-1]] * (NPC + 1 - len(e)) if name.startswith("p") else list(e)
        return f"inline constexpr double {name}[{len(e)}] = {{{', '.join(repr(float(q)) for q in e)}}};"
    L = ["// Generated by tools/tablegen/gen_branch_table.py. Do not edit.", "#pragma once", "",
         "namespace glam_branch {", f"// {msg}",
         f"inline constexpr int DL = {dl}, DM = {dm}, DV = {dv};",
         f"inline constexpr int NPC = {NPC}, NM = {len(MU_E)-1}, NV = {len(V_E)-1};",
         arr("p_inner", P_E[0]), arr("p_outer", P_E[1]), arr("mu_e", MU_E), arr("v_e", V_E)]
    for name, co in (("coefL", coefL), ("coefR", coefR)):
        L.append(f"alignas(64) inline constexpr float {name}[{co.shape[0]}][{co.shape[1]}] = {{")
        L.append(",\n".join("  {" + ", ".join(repr(float(np.float32(q))) + "f" for q in row) + "}" for row in co))
        L.append("};")
    L.append("}  // namespace glam_branch")
    open(out, "w").write("\n".join(L) + "\n")
    print("wrote", out, f"{2 * coefL.size * 4 / 1024:.1f} KB (float32)")


if __name__ == "__main__":
    main()
