"""Conditioning floor of the reference derivatives: the largest relative change of the exact J
(and H) when any one of the 7 input doubles moves by one ulp, kappa_J and kappa_H (same norm as
sens_validate: max |entry change| / max |entry|). No double-precision method can be expected to
beat it. Computed for the worst g-lam cases of a family (after sens_validate.py grade) and for a
random sample, to tell ill-conditioned derivatives from implementation error.

Usage: python validation/sens_condition.py <family> [n_worst=40] [n_random=40] [workers]
"""
import sys
from multiprocessing import Pool

import numpy as np

import geelam.validate as V
import sens_validate as S

mp = V.mp


def one(args):
    y, M, br = args
    mp.mp.dps = S.DPS
    r1, r2, tof = list(y[:3]), list(y[3:6]), float(y[6])
    zs, long_way, _ = V.uv_roots(r1, r2, tof, 1.0, M)
    z = zs[0] if M == 0 else zs[0 if br < 0 else 1]
    _, J0, H0 = S.derivs(list(y[:7]), long_way, M, z)
    kJ = kH = 0.0
    for k in range(7):
        yy = np.array(y[:7]); yy[k] = np.nextafter(yy[k], np.inf)
        zp, lw, _ = V.uv_roots(list(yy[:3]), list(yy[3:6]), float(yy[6]), 1.0, M, long_way=long_way)
        if len(zp) != len(zs):
            return np.inf, np.inf
        _, J, H = S.derivs(list(yy), long_way, M, zp[0] if M == 0 else zp[0 if br < 0 else 1])
        kJ = max(kJ, np.abs(J - J0).max() / np.abs(J0).max())
        kH = max(kH, np.abs(H - H0).max() / np.abs(H0).max())
    return kJ, kH


def main():
    fam = sys.argv[1]
    nw = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    nr = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else None
    d = np.load(f"{S.OUT}/sens_{fam}.npz"); e = np.load(f"{S.OUT}/sens_{fam}_errors.npz")
    y, eJ, eH = d["y"], e["glam_J"], e["glam_H"]
    worst = list(np.argsort(-np.where(np.isfinite(eH), np.maximum(eJ, eH), -1))[:nw])
    rnd = list(np.random.default_rng(0).choice(len(y), nr, replace=False))
    idx = worst + [i for i in rnd if i not in worst]
    with Pool(workers) as P:
        K = P.map(one, [(y[i], int(y[i, 7]), int(y[i, 8])) for i in idx], chunksize=1)
    print(f"sens_{fam}: derivative conditioning (kappa_J, kappa_H = worst relative change of the exact "
          f"J, H under a 1-ulp change of one input)")
    for label, sel in (("worst", idx[:len(worst)]), ("random", idx[len(worst):])):
        if not sel:
            continue
        k = np.array([K[idx.index(i)] for i in sel])
        rJ = eJ[sel] / np.maximum(k[:, 0], 1e-300); rH = eH[sel] / np.maximum(k[:, 1], 1e-300)
        print(f"  {label:6s} n={len(sel):3d}  err_J max {eJ[sel].max():.1e}  kappa_J median {np.median(k[:, 0]):.1e}  "
              f"err_J/kappa_J max {rJ.max():.1f} | err_H max {eH[sel].max():.1e}  kappa_H median {np.median(k[:, 1]):.1e}  "
              f"err_H/kappa_H max {rH.max():.1f}")
    if "-v" in sys.argv:
        for j, i in enumerate(idx[:len(worst)]):
            print(f"    #{i} M={int(y[i,7])} br={int(y[i,8])} errJ {eJ[i]:.1e} kJ {K[j][0]:.1e} errH {eH[i]:.1e} kH {K[j][1]:.1e}")


if __name__ == "__main__":
    main()
