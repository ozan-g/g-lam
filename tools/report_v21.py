"""Write docs/results_v2_1.md: g-lam 2.1 (C library) next to every other solver, from results/v21/ and,
for the accuracy of solvers whose code has not changed, results/v2/.

    python tools/report_v21.py
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R2, R21 = os.path.join(ROOT, "results", "v2"), os.path.join(ROOT, "results", "v21")
NAME = {"g-lam": "g-lam 2.1", "g-lam_two_calls": "g-lam 2.1, two calls", "g-lam_headers": "g-lam C++ headers", "excali": "EXCALI",
        "izzo": "Izzo", "gooding": "Gooding", "ivlam2": "ivLam2", "ivlam1": "ivLam1", "ccs": "ConfluentContour",
        "fastlambert": "Fastlambert (portable)", "arora_fat": "Arora (toolkit)", "mcelreath": "McElreath", "vallado": "Vallado",
        "battin": "Battin", "avanzini": "Avanzini", "gauss": "Gauss"}
ZERO = ["main", "hyperbolic", "nearpara", "longtof", "near180", "near0", "near360", "nearsame"]
MREV = ["mrev1", "mrev5", "mrev20", "mrev100", "mrev1000", "mrev100000"]


def short(p):
    s = p.split("/")[-1].replace(".bin", "")
    return s.replace("acc_", "").replace("_acc", "").replace("time_", "")


t, spread = {}, {}
for v in ("a", "b", "c", "ivlam1", "porkchop"):
    for r in csv.reader(open(os.path.join(R21, f"compare_time_{v}.csv"))):
        k = "ivlam1" if r[2].startswith("ivlam1") else r[2]
        t.setdefault(short(r[1]), {}).setdefault(k, []).append(float(r[4]))
best = {s: {k: min(v) for k, v in d.items()} for s, d in t.items()}

acc = {}
for path, skip in ((os.path.join(R2, "accuracy_all_m2.csv"), {"g-lam"}),
                   (os.path.join(R2, "survey_acc.csv"), {"g-lam", "excali", "izzo", "gooding", "ivlam2"}),
                   (os.path.join(R21, "compare_accuracy.csv"), set())):
    for r in csv.reader(open(path)):
        k = "ivlam1" if len(r) > 2 and r[2].startswith("ivlam1") else (r[2] if len(r) > 2 else "")
        if len(r) >= 11 and r[0] != "compiler" and k not in skip and k in NAME and int(r[8]):
            acc.setdefault(r[1], {})[k] = r


def group(p):
    return "val" if "/val/" in p else "scen" if "scenarios" in p else "stress"


def fails(k, sets):
    """(errors above 1e-8 or unsolved, those beyond the conditioning floor, problems, sets with one beyond the floor)"""
    rows = [(p, acc[p][k]) for p in sets if k in acc[p]]
    b = [(p, max(0, int(r[10]))) for p, r in rows]
    return sum(int(r[7]) for _, r in rows), sum(x for _, x in b), sum(int(r[8]) for _, r in rows), [short(p) for p, x in b if x], len(rows)


def clean(s):
    """solvers with no failure beyond the conditioning floor on the accuracy sample of timing set s"""
    d = acc["data/scenarios/earth_mars_zero_acc.bin" if s.startswith("earth_mars") else f"data/acc_{s}.bin"]
    return {k for k, r in d.items() if int(r[10]) == 0}


order = ["g-lam", "g-lam_headers", "excali", "ccs", "fastlambert", "izzo", "ivlam2", "ivlam1", "gooding", "arora_fat", "mcelreath",
         "vallado", "battin", "avanzini", "gauss"]
out = []


def speed(sets, cols):
    out.append("| set | " + " | ".join(NAME[c] for c in cols) + " |\n|" + "---|" * (len(cols) + 1) + "\n")
    for s in sets:
        ok = clean(s)
        cell = lambda c: "—" if c not in best[s] else f"{best[s][c]:.0f}" + ("" if c.startswith("g-lam") or c in ok else "†")  # noqa: E731
        out.append(f"| {s} | " + " | ".join(cell(c) for c in cols) + " |\n")


out.append("""# g-lam 2.1 next to other solvers

Written by `tools/report_v21.py` from [`results/v21/`](../results/v21) and, for the accuracy of solvers whose code has not changed,
[`results/v2/`](../results/v2). Measured on 29 December 2026.

## How to read this page

- **One computer.** One performance core of an Apple M2, otherwise idle. The order may be different on other processors. A similar run on an AMD Ryzen 5 5500: [results_ryzen.md](results_ryzen.md). No Intel processor was timed.
- **What g-lam 2.1 is here:** the C library, called one problem at a time through its public functions (Python uses the same library). The column
  "C++ headers" is the headers without the tables, that is, the slower 2.0 solver.
- **Everyone is timed the same way:** in one program, on the same problems, in shuffled order, at `-O3 -mcpu=native` (Clang 21; Fortran by gfortran 16.2).
  In earlier runs, where the linker puts code moved one solver's time by up to 28%, so three programs were built with different layouts, one of them with exactly
  the authors' own flags for EXCALI, ConfluentContour and Fastlambert. Every solver, g-lam included, gets its best median of the three.
  The slowest solvers, which this cannot help enough to matter, were timed in one, and ivLam1 in a program of its own, in two layouts.
- **Newer version not measured.** EXCALI was changed on 30 December 2026 (8662799), after these measurements. Its authors report 16–23% less time per `excali_solve` call on an Apple M1 Pro, and it can now return first derivatives. We have not measured that version.
- **Versions.** EXCALI 5eea3af (22 December 2026), ConfluentContour 8b0194a, Fastlambert 0.2.0 (ffe5dfc), ivLam2 2.41 (2.50 gave the same accuracy and
  was no faster), ivLam1 1.06. The others are ports of published code, not the authors' own programs; which ones, and what was changed, is in
  [benchmark_fairness.md](benchmark_fairness.md).
- **Not tested:** Fastlambert's AVX-512 batch version, which is the one its author recommends and cannot run on this machine; ivLam built with Intel Fortran, which its author
  uses; the batch calls of EXCALI, ConfluentContour, ivLam and Fastlambert, which are faster per problem than their single calls. So nothing here
  compares batch speed.

## 1. Speed

Median nanoseconds per problem. † has failures on that set (§2); a solver that declines a problem returns quickly.

### Zero revolutions

""")
speed(ZERO + ["earth_mars_zero", "earth_mars_zero_shuf"], order)
out.append("\nearth_mars_zero is an Earth–Mars porkchop grid in its natural order; `_shuf` is the same grid shuffled.\n")
out.append("""
### Multiple revolutions: both solutions of one M

g-lam, Izzo, ivLam2, Gooding and McElreath return both solutions from one call. EXCALI and ConfluentContour return one per call, so they need two; g-lam 2.1
is therefore also shown with two calls, which is the like-for-like comparison with them, and the one that counts if only one solution is needed.

""")
speed(MREV, ["g-lam", "g-lam_two_calls"] + [c for c in order[1:] if c in best["mrev1"]])
vals, stress, scen = ([p for p in acc if group(p) == g] for g in ("val", "stress", "scen"))
out.append("""
## 2. Failures

Errors above 1e-8 or no answer / of these, not explained by the conditioning of the problem (above 10 κ, [limitations.md](limitations.md) §2). Solvers without
multiple revolutions were given only the zero-revolution problems.

| solver | 2.6 M constructed problems | attempted | stress sets with a failure beyond the floor | mission sets with one |
|---|---|---|---|---|
""")
for k in [c for c in order if c != "g-lam_headers"]:
    a, b, c = fails(k, vals), fails(k, stress), fails(k, scen)
    out.append(f"| {NAME[k]} | {a[0]:,} / {a[1]:,} | {a[2]:,} | {len(b[3])} of {b[4]} | {len(c[3])} of {c[4]} |\n")
e = fails("excali", stress)
out.append(f"""
Many stress problems are far from anything a mission needs, and several of these methods were not designed for them. McElreath, Avanzini and Gauss were
tested through ports of lamberthub's versions, so their counts may not represent the authors' own code ([benchmark_fairness.md](benchmark_fairness.md) §3);
why each solver fails where it does: [failure_analysis.md](failure_analysis.md).

**EXCALI** has failures on {len(e[3])} stress sets: {", ".join(e[3])}.
- x_mrev_tight is ill-posed by design: the flight time is within rounding of the minimum.
- hunt_nearpar was collected by searching for weak points of g-lam, near the parabola and with endpoints as close as 1e-15 rad.
- On x_ultrafast, {acc["data/acc_x_ultrafast.bin"]["excali"][10]} of 3,000 answers are off by up to {float(acc["data/acc_x_ultrafast.bin"]["excali"][6]):.0e}, with a success status. They are
  extremely fast arcs (flight times of 6e-10 to 5e-5 √(r³/μ)) longer than 180°. They appear with every compiler setting tried, down to no optimisation. EXCALI's version of
  27 November (6e51944) had none on this set.

## 3. Where another solver is better

""")
mx, md = [], []
for p in vals + stress + scen:
    d = {k: r for k, r in acc[p].items() if k != "g-lam_headers"}
    for col, lst in ((6, mx), (3, md)):
        b = min(d, key=lambda k: float(d[k][col]))
        if float(d[b][col]) < float(d["g-lam"][col]):
            lst.append((("constructed " if group(p) == "val" else "") + short(p), d["g-lam"][col], d[b][col], NAME[b]))
n = len(vals + stress + scen)
quick = [(s, k, best[s][k]) for s in ZERO + MREV for k in best[s] if k in NAME and not k.startswith("g-lam") and best[s][k] < best[s]["g-lam"]]
two = [(s, k, best[s][k]) for s in MREV for k in best[s] if k in NAME and not k.startswith("g-lam") and best[s][k] < best[s]["g-lam_two_calls"]]
out.append("**Speed.** " + ("Faster than g-lam 2.1: " + "; ".join(f"{NAME[k]} on {s} ({v:.0f} against {best[s]['g-lam']:.0f} ns"
           + ("" if k in clean(s) else f", leaving {100 * int(acc[f'data/acc_{s}.bin'][k][10]) / int(acc[f'data/acc_{s}.bin'][k][8]):.0f}% of the problems unsolved or wrong") + ")" for s, k, v in quick) + "."
           if quick else "None on these 14 sets.") + "\n\n")
out.append(f"**Accuracy.** g-lam 2.1 has the smallest largest error on {n - len(mx)} of {n} sets and the smallest median error on {n - len(md)}. The others, all at "
           "rounding level:\n\n| set | g-lam 2.1 | best | solver |\n|---|---|---|---|\n")
out += [f"| {a} (largest) | {float(b):.1e} | {float(c):.1e} | {d} |\n" for a, b, c, d in mx]
out += [f"| {a} (median) | {float(b):.2e} | {float(c):.2e} | {d} |\n" for a, b, c, d in md]
out.append("\n## 4. Error against the conditioning floor\n\nError divided by κ, the change of the exact answer when one input moves by one unit in the last place.\n\n"
           + open(os.path.join(R21, "kappa_ratio.txt")).read())
open(os.path.join(ROOT, "docs", "results_v2_1.md"), "w").write("".join(out))

print("sets", n, "largest best on", n - len(mx), "median best on", n - len(md), "worst of the others", max(float(x[1]) for x in mx))
for s in ZERO + MREV:
    g, c = best[s]["g-lam"], {k: v for k, v in best[s].items() if k in NAME and not k.startswith("g-lam") and k in clean(s)}
    b = min(c, key=c.get)
    print(f"{s:11s} g-lam {g:6.1f}  next clean {b} {c[b]:.1f} ({c[b] / g:.2f}x)  EXCALI {best[s]['excali']:.1f} ({best[s]['excali'] / g:.2f}x)",
          f"two calls {best[s]['g-lam_two_calls']:.1f} ({best[s]['excali'] / best[s]['g-lam_two_calls']:.2f}x)" if s in MREV else "",
          f"headers {best[s]['g-lam_headers']:.1f}", "spread>5%:", {k: f"{max(v) / min(v):.2f}" for k, v in t[s].items() if max(v) > 1.05 * min(v)})
print("faster", quick, "faster than two calls", two)
