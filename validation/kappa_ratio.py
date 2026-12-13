"""Distribution of g-lam's error relative to the conditioning floor, err / kappa, on the constructed
families in data/val (cases, 50-digit references, kappa). Usage: python validation/kappa_ratio.py"""
import struct
import numpy as np
import geelam


def load(p, w=None):
    d = open(p, "rb").read(); n = struct.unpack("<q", d[:8])[0]
    a = np.frombuffer(d[8:], "<f8"); return a.reshape(n, w or a.size // n)


def rel(v, ref):
    return np.linalg.norm(v - ref, axis=1) / np.linalg.norm(ref, axis=1)


print("| family | solutions | median err/κ | p99 | p99.9 | max |\n|---|---|---|---|---|---|")
allr = []
for fam in ("zero", "hyperbolic", "tof_zero", "near_singular_zero", "mrev", "tof_mrev", "near_singular_mrev"):
    mrev = "mrev" in fam
    C = load(f"data/val/{fam}.bin", 9 if mrev else 8); R = load(f"data/val/{fam}.ref.bin"); K = load(f"data/val/{fam}.cond.bin", 1)[:, 0]
    r = []
    if not mrev:
        v1, v2, st = geelam.solve(C[:, :3], C[:, 3:6], C[:, 6])
        e = np.maximum(rel(v1, R[:, 0:3]), rel(v2, R[:, 3:6])); r.append(e / K)
    else:
        order = np.argsort(C[:, 8], kind="stable")
        Ms, starts = np.unique(C[order, 8], return_index=True)
        bounds = list(starts) + [len(order)]
        for j, M in enumerate(Ms.astype(int)):
            s = order[bounds[j]:bounds[j + 1]]
            for k, br in enumerate(("short", "long")):
                v1, v2, st = geelam.solve(C[s, :3], C[s, 3:6], C[s, 6], M=int(M), branch=br, nthreads=1)
                ref = R[s, 1 + 6 * k: 7 + 6 * k]
                r.append(np.maximum(rel(v1, ref[:, :3]), rel(v2, ref[:, 3:])) / K[s])
    r = np.concatenate(r); r = r[np.isfinite(r)]; allr.append(r)
    q = np.quantile(r, [.5, .99, .999, 1])
    print(f"| {fam} | {len(r):,} | {q[0]:.2f} | {q[1]:.1f} | {q[2]:.1f} | {q[3]:.1f} |")
a = np.concatenate(allr); q = np.quantile(a, [.5, .99, .999, 1])
print(f"| **all** | {len(a):,} | {q[0]:.2f} | {q[1]:.1f} | {q[2]:.1f} | {q[3]:.1f} |")
