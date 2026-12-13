"""g-lam derivative error by chord length c/R on the near-singular derivative set (after
sens_validate.py build/grade near_singular), split into zero- and multi-revolution. Documents the
second-derivative precision limit at very short chords (docs/sensitivities.md, docs/limitations.md)."""
import math
import numpy as np
d = np.load("data/val/sens_near_singular.npz"); e = np.load("data/val/sens_near_singular_errors.npz")
y, eH, eJ = d["y"], e["glam_H"], e["glam_J"]
r1, r2 = y[:, :3], y[:, 3:6]; R = np.linalg.norm(r1, axis=1); q = np.linalg.norm(r2 - r1, axis=1) / R
th = np.arctan2(np.linalg.norm(np.cross(r1, r2), axis=1), np.einsum('ij,ij->i', r1, r2))
iv = "ivlam_J" in e.files
iJ, iH = (e["ivlam_J"], e["ivlam_H"]) if iv else (None, None)
print("| c/R | M | n | J max err | H max err | H err / (1e-16 R/c) |" + (" ivLam2 J max | ivLam2 H max | ivLam2 failed | J: g-lam better / ivLam2 better |" if iv else ""))
print("|---|---|---|---|---|---|" + ("---|---|---|---|" if iv else ""))
for lo, hi in ((1e-13, 1e-11), (1e-11, 1e-9), (1e-9, 1e-7), (1e-7, 1e-5), (1e-5, 1e-3), (1e-3, 0.05)):
    for name, m in (("0", y[:, 7] == 0), ("≥1", y[:, 7] > 0)):
        s = (q >= lo) & (q < hi) & m & (math.pi - th > 1e-3)
        if s.sum():
            row = f"| {lo:.0e}–{hi:.0e} | {name} | {s.sum()} | {eJ[s].max():.1e} | {eH[s].max():.1e} | {np.max(eH[s] * q[s] / 1e-16):.0f} |"
            if iv:
                f = np.isfinite(iJ[s])
                a, b = eJ[s][f], iJ[s][f]
                row += (f" {b.max() if f.any() else float('nan'):.1e} | {iH[s][f].max() if f.any() else float('nan'):.1e} | {int((~f).sum())} |"
                        f" {int((a < b / 2).sum())} / {int((b < a / 2).sum())} |")
            print(row)
s = (math.pi - th) < 1e-3
print(f"\nnear pi (pi - theta < 1e-3): n={s.sum()} J max {eJ[s].max():.1e} H max {eH[s].max():.1e}")
