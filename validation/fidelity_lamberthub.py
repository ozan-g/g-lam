"""Run the ORIGINAL lamberthub solvers (pure Python; numba replaced by a no-op shim) on the first
k cases of a test set, with the same tolerances as the C++ ports, and print per-case errors
against the 60-digit reference.  Usage (PYTHONPATH must contain the shim and lamberthub/src):
    python fidelity_lamberthub.py cases.bin ref.bin k
"""
import struct, sys, warnings
import numpy as np
warnings.filterwarnings("ignore")
from lamberthub import avanzini2008, gauss1809, mcelreath2025

def load(p, w):
    f = open(p, "rb"); (n,) = struct.unpack("<q", f.read(8)); return np.frombuffer(f.read(), dtype="<f8").reshape(n, w)

C, R = load(sys.argv[1], 8), load(sys.argv[2], 7)
k = int(sys.argv[3])
cfg = {
    "avanzini": (avanzini2008, dict(atol=0, rtol=1e-14, maxiter=100)),
    "gauss": (gauss1809, dict(atol=1e-14, rtol=0, maxiter=250)),
    "mcelreath": (mcelreath2025, dict(atol=0, rtol=1e-14, maxiter=35)),
}
rel = lambda a, b: np.linalg.norm(a - b) / np.linalg.norm(b)
for i in range(k):
    r1, r2, tof = C[i, 0:3].copy(), C[i, 3:6].copy(), C[i, 6]
    for name, (fn, kw) in cfg.items():
        try:
            v1, v2, it, _ = fn(1.0, r1, r2, tof, full_output=True, **kw)
            e = max(rel(v1, R[i, 0:3]), rel(v2, R[i, 3:6]))
            if not np.isfinite(e): e = np.inf
        except Exception:
            e, it = np.inf, -1
        print(f"{i},{name},{e:.3e},{it}")
