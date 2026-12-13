"""Cross-check g-lam against Lambert solvers that anyone can install with pip, on problems
constructed from known orbits with 50-digit references (geelam.validate). Needs none of this
repository's benchmark harness, so an independent validator can run it in a fresh environment:

    pip install g-lam[validate] lamberthub        # any subset of the third-party packages
    conda install -c conda-forge pykep            # pykep is distributed through conda-forge
    python validation/crosscheck_pip.py --n 5000

Solvers used when installed (each through its own public API, as a user would call it):
  pykep       pykep.lambert_problem                (ESA; Izzo 2015)
  lamberthub  izzo2015, gooding1990, arora2013, vallado2013, avanzini2008 (pure-Python reference implementations)
  hapsira / poliastro   core.iod.izzo / vallado   (if importable)
Reported per solver: median, p99.9 and max relative velocity error, and failures (error > 1e-8,
an exception or a non-finite result). Zero-revolution problems from the 'zero' family, and
multi-revolution problems (both branches) from 'mrev' where the solver supports them.
"""
import argparse
import math
import time
import warnings

import numpy as np

import geelam
import geelam.validate as V


def solvers():
    out = {"g-lam": lambda r1, r2, t, M, br: geelam.solve(r1, r2, t, M=M, branch=br)}
    try:
        import pykep as pk

        def pykep_solve(r1, r2, t, M, br):
            # pykep 3 API: lambert_problem(r0, r1, tof, mu, cw, multi_revs); solutions in .v0 / .v1,
            # ordered 0 rev, then two per revolution count
            lp = pk.lambert_problem(list(r1), list(r2), t, 1.0, False, M)
            v0, v1 = lp.v0, lp.v1
            if M == 0:
                return np.array(v0[0]), np.array(v1[0])
            cand = [(np.array(v0[k]), np.array(v1[k])) for k in (2 * M - 1, 2 * M) if k < len(v0)]
            if len(cand) < 2:
                raise RuntimeError("no M-revolution solution returned")
            # pick the requested branch by semi-major axis (no naming assumption)
            a = [1 / (2 / np.linalg.norm(r1) - c[0] @ c[0]) for c in cand]
            return cand[int(np.argmin(a) if br == "short" else np.argmax(a))]
        out["pykep (Izzo)"] = pykep_solve
    except ImportError:
        pass
    try:
        import lamberthub as lh

        def wrap(f, multi):
            def call(r1, r2, t, M, low):
                v1, v2 = f(1.0, np.array(r1), np.array(r2), t, M=M, prograde=True, low_path=low,
                           maxiter=100, atol=1e-12, rtol=1e-12)
                return np.asarray(v1, dtype=float), np.asarray(v2, dtype=float)

            def g(r1, r2, t, M, br):
                if M and not multi:
                    raise NotImplementedError
                if M == 0:
                    return call(r1, r2, t, 0, True)
                # both paths, then pick the requested branch by semi-major axis (no naming assumption)
                cand = [call(r1, r2, t, M, low) for low in (True, False)]
                a = [1 / (2 / np.linalg.norm(r1) - c[0] @ c[0]) for c in cand]
                return cand[int(np.argmin(a) if br == "short" else np.argmax(a))]
            return g
        for name, multi in (("izzo2015", True), ("gooding1990", True), ("arora2013", True),
                            ("vallado2013", False), ("avanzini2008", False)):
            if hasattr(lh, name):
                out[f"lamberthub {name}"] = wrap(getattr(lh, name), multi)
    except ImportError:
        pass
    for pkg in ("hapsira", "poliastro"):
        try:
            mod = __import__(f"{pkg}.core.iod", fromlist=["izzo", "vallado"])

            def hp(r1, r2, t, M, br, mod=mod):
                if M:
                    raise NotImplementedError
                v1, v2 = mod.izzo.lambert(1.0, np.array(r1), np.array(r2), t, M=0, prograde=True, lowpath=True)
                return np.asarray(v1), np.asarray(v2)
            out[f"{pkg} izzo"] = hp
            break
        except Exception:
            continue
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--n", type=int, default=2000, help="problems per family")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    S = solvers()
    print(f"g-lam {geelam.__version__}; third-party solvers found: {', '.join(k for k in S if k != 'g-lam') or 'none'}")
    for fam in ("zero", "mrev"):
        cases, _ = V.generate(fam, a.n, a.seed, with_kappa=False)
        print(f"\n{fam}: {len(cases)} constructed problems (50-digit references)")
        print(f"  {'solver':24s} {'median':>9s} {'p99.9':>9s} {'max':>9s} {'fails':>7s} {'time/solve':>11s}")
        for name, f in S.items():
            errs, fails, t0, n = [], 0, time.perf_counter(), 0
            for c in cases:
                for k, br in enumerate(("long",) if c["M"] == 0 else ("short", "long")):
                    ref = c["ref"][0] if c["M"] == 0 else c["ref"][k]
                    try:
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore")
                            v1, v2 = f(c["r1"], c["r2"], c["tof"], c["M"], br)
                        e = max(np.linalg.norm(v1 - ref[:3]) / np.linalg.norm(ref[:3]),
                                np.linalg.norm(v2 - ref[3:]) / np.linalg.norm(ref[3:]))
                    except NotImplementedError:
                        e = None
                    except Exception:
                        e = math.inf
                    n += 1
                    if e is None:
                        continue
                    if not (e <= 1e-8):
                        fails += 1
                    errs.append(e if math.isfinite(e) else np.nan)
            dt = (time.perf_counter() - t0) / max(n, 1)
            if not errs:
                print(f"  {name:24s} (no multi-revolution support)")
                continue
            e = np.array(errs)
            fin = e[np.isfinite(e)]
            print(f"  {name:24s} {np.median(fin):9.1e} {np.quantile(fin, .999):9.1e} {fin.max():9.1e} {fails:7d} {dt * 1e6:9.1f} us")


if __name__ == "__main__":
    main()
