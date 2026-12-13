"""Accuracy triage of lamberthub solvers not yet ported (survey 2026-11-27).
Same sets, references, metric and failure rule as the C++ harness:
fail = no answer, non-finite, or error > max(1e-8, 10 kappa). Pure Python (numba stubbed out).
usage: python tools/survey_lamberthub.py <n_per_set> <tol:default|tight> [solver ...]"""
import sys, time, signal, warnings, numpy as np
G = __file__.rsplit("/tools/", 1)[0]
sys.path[:0] = [G + "/tools/survey_stub", G + "/baselines/lamberthub/src"]
warnings.filterwarnings("ignore")
from lamberthub.p_solvers.jiang import jiang2016
from lamberthub.p_solvers.pan import pan2016
from lamberthub.regularization.delatorre import delatorre2018
from lamberthub.series_solvers.thorne import thorne2004
from lamberthub.universal_solvers.der import der2011
from lamberthub.universal_solvers.negrete import negrete2024
SOLVERS = {"der": (der2011, True), "delatorre": (delatorre2018, True), "negrete": (negrete2024, True),
           "thorne": (thorne2004, False), "jiang": (jiang2016, False), "pan": (pan2016, False)}
ZERO = "main hyperbolic nearpara longtof near180 near0 near360 nearsame".split()
MREV = "mrev1 mrev5 mrev20 mrev100 mrev_nearmin1 mrev_far1 mrev_nearsame1".split()

def load(s, w):
    raw = np.fromfile(f"{G}/data/acc_{s}.bin", dtype=np.float64)
    n = int(raw[:1].view(np.int64)[0]); return raw[1:1 + n * w].reshape(n, w)
def ref(s, w):
    raw = np.fromfile(f"{G}/data/acc_{s}.ref.bin", dtype=np.float64)
    n = int(raw[:1].view(np.int64)[0]); return raw[1:1 + n * w].reshape(n, w)
def cond(s):
    raw = np.fromfile(f"{G}/data/acc_{s}.cond.bin", dtype=np.float64); return raw[1:]
rel = lambda a, b: np.linalg.norm(a - b) / np.linalg.norm(b)

HANGS = [0]
def _alarm(*_): raise TimeoutError
signal.signal(signal.SIGALRM, _alarm)
def call(f, r1, r2, t, M, low, kw):
    signal.setitimer(signal.ITIMER_REAL, 2.0)   # a solve that runs > 2 s counts as a failure (hang)
    try:
        v1, v2 = f(1.0, r1, r2, t, M=M, is_prograde=True, is_low_path=low, **kw)[:2]
        v1, v2 = np.asarray(v1, float), np.asarray(v2, float)
        return (v1, v2) if np.all(np.isfinite(v1)) and np.all(np.isfinite(v2)) else None
    except TimeoutError:
        HANGS[0] += 1; return None
    except Exception:
        return None
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)

def main():
    n = int(sys.argv[1]); tol = sys.argv[2]; names = sys.argv[3:] or list(SOLVERS)
    only = [x for x in names if x.startswith("set=")]; names = [x for x in names if not x.startswith("set=")]
    kw = {} if tol == "default" else dict(atol=1e-14, rtol=1e-14, maxiter=200)
    print("solver,set,n,median,p99,max,fails_1e-8,fails_10kappa,us_per_solve_python,hangs", flush=True)
    for name in names:
        f, multi = SOLVERS[name]
        for s in [x for x in ZERO + (MREV if multi else []) if not only or "set=" + x in only]:
            HANGS[0] = 0
            m = s.startswith("mrev"); C = load(s, 9 if m else 8); R = ref(s, 14 if m else 7); K = cond(s)
            idx = np.linspace(0, len(C) - 1, min(n, len(C))).astype(int)
            errs, f8, fk = [], 0, 0; t0 = time.perf_counter(); cnt = 0
            for i in idx:
                r1, r2, t = C[i, 0:3], C[i, 3:6], C[i, 6]
                if not m:
                    out = call(f, r1, r2, t, 0, True, kw); cnt += 1
                    e = np.inf if out is None else max(rel(out[0], R[i, 0:3]), rel(out[1], R[i, 3:6]))
                else:
                    M = int(C[i, 8]); ex = R[i, 0] > 0
                    a = call(f, r1, r2, t, M, True, kw); b = call(f, r1, r2, t, M, False, kw); cnt += 2
                    if not ex:
                        if a is not None or b is not None:   # claimed a solution that does not exist
                            f8 += 1; fk += np.isfinite(K[i])
                        continue
                    if a is None or b is None: e = np.inf
                    else:
                        e1 = max(rel(a[0], R[i, 1:4]), rel(a[1], R[i, 4:7]), rel(b[0], R[i, 7:10]), rel(b[1], R[i, 10:13]))
                        e2 = max(rel(a[0], R[i, 7:10]), rel(a[1], R[i, 10:13]), rel(b[0], R[i, 1:4]), rel(b[1], R[i, 4:7]))
                        e = min(e1, e2)
                if not np.isfinite(e): e = np.inf
                errs.append(e); f8 += not (e < 1e-8); fk += not (e <= max(1e-8, 10 * K[i]))
            dt = (time.perf_counter() - t0) / max(cnt, 1) * 1e6
            E = np.sort(np.array(errs)) if errs else np.array([np.nan])
            q = lambda p: E[min(len(E) - 1, int(p * len(E)))]
            print(f"{name},{s},{len(idx)},{q(.5):.2e},{q(.99):.2e},{E[-1]:.2e},{f8},{fk},{dt:.0f},{HANGS[0]}", flush=True)

main()
