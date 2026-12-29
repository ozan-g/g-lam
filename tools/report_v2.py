"""Writes docs/results_v2.md, every table of the g-lam 2.0 campaign, from the raw files in results/v2/ (2.0) and
results/ (1.0, for comparison). Usage: python tools/report_v2.py"""
import csv
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R2, R1 = os.path.join(ROOT, "results", "v2"), os.path.join(ROOT, "results")
NAME = {"g-lam": "g-lam 2.0", "izzo": "Izzo", "gooding": "Gooding", "ivlam2": "ivLam2", "ivlam1": "ivLam1", "ivlam1_hires": "ivLam1",
        "mcelreath": "McElreath", "arora_fat": "Arora (toolkit)", "avanzini": "Avanzini", "vallado": "Vallado", "battin": "Battin",
        "gauss": "Gauss", "excali": "EXCALI", "ccs": "ConfluentContour", "fastlambert": "Fastlambert"}
MAIN = ["izzo", "gooding", "ivlam2", "ivlam1_hires", "mcelreath", "arora_fat", "avanzini", "vallado", "battin", "gauss"]
SURV = ["excali", "ccs", "fastlambert"]
short = lambda p: p.split("/")[-1].replace(".bin", "").replace("acc_", "").replace("_acc", "").replace("time_", "")  # noqa: E731


def rows(d, f):
    p = os.path.join(d, f)
    return [r for r in csv.reader(open(p)) if len(r) > 4 and r[0] != "compiler"]


def times(d, f, comp):
    t = {}
    for r in rows(d, f):
        if r[0].lower().startswith(comp):
            t.setdefault(short(r[1]), {})[r[2]] = float(r[4])
    return t


def table(head, body):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(b) + " |" for b in body]) + "\n"


def speed(t2, t1, sets, cols, extra=None):
    body = []
    for s in sets:
        d = dict(t2.get(s, {}))
        if extra:
            d.update({k: v for k, v in extra.get(s, {}).items() if k in SURV})
        if "g-lam" not in d:
            continue
        o = t1.get(s, {}).get("g-lam")
        best = min(v for k, v in d.items() if k in cols or k == "g-lam")
        f = lambda v: "—" if v is None else (f"**{v:.0f}**" if v == best else f"{v:.0f}")  # noqa: E731
        body.append([s, f(d["g-lam"]), f"{o:.0f}" if o else "—", f"−{100 * (1 - d['g-lam'] / o):.0f}%".replace("−-", "+") if o else "—"]
                    + [f(d.get(c)) for c in cols])
    return table(["set", "g-lam 2.0", "g-lam 1.0", "change"] + [NAME[c] for c in cols], body)


def accuracy():
    a = {}
    for f in ("accuracy_all_m2.csv", "survey_acc.csv"):
        for r in rows(R2, f):
            a.setdefault(r[1], {}).setdefault(r[2], r)
    return a


def acc_table(a, sets, cols, old):
    body = []
    for p in sets:
        d = a[p]
        def cell(r):
            if r is None:
                return "—"
            k = int(r[10]) if int(r[10]) >= 0 else int(r[7])
            m = float(r[6])
            return (f"{m:.1e} " if m < 100 else "") + f"({r[7]} / {k})"
        o = old.get(p, {}).get("g-lam")
        body.append([short(p), d["g-lam"][8], cell(d["g-lam"]), cell(o)] + [cell(d.get(c)) for c in cols])
    return table(["set", "n", "g-lam 2.0", "g-lam 1.0"] + [NAME[c] for c in cols], body)


def not_best(a, k, fmt):
    """Sets on which another solver has a smaller error in column k: (table, sets won, sets)."""
    body, n = [], 0
    for p in sorted(a, key=lambda p: (p.split("/")[1], "mrev" in p, p)):
        g = float(a[p]["g-lam"][k])
        others = [(float(r[k]), s) for s, r in a[p].items() if s != "g-lam" and float(r[k]) == float(r[k])]
        if g != g or int(a[p]["g-lam"][8]) == 0 or not others or short(p) == "cislunar_mrev":
            continue
        n += 1
        b = min(others)
        if g > b[0]:
            body.append([short(p), fmt % g, fmt % b[0], LONG.get(b[1], NAME.get(b[1], b[1]))])
    return table(["set", "g-lam 2.0", "best", "solver"], body), n - len(body), n


LONG = {"ccs_api": "ConfluentContour", "ivlam1_hires": "ivLam1", "lh_thorne": "Thorne (lamberthub)", "lh_der": "Der (lamberthub)",
        "fex_oldenhuis": "Oldenhuis (FEX)", "exact_v22": "Exact v22"}
ZERO = ["main", "hyperbolic", "nearpara", "longtof", "near180", "near0", "near360", "nearsame"]
MREV = ["mrev1", "mrev5", "mrev20", "mrev100", "mrev1000", "mrev100000"]
clang2, clang1 = times(R2, "timing_same_m2.csv", "clang"), times(R1, "timing_same_m2.csv", "clang")
gcc2, gcc1 = times(R2, "timing_same_m2.csv", "gcc"), times(R1, "timing_same_m2.csv", "gcc")
surv = times(R2, "survey_time.csv", "clang")
scen = [s for s in clang2 if s not in ZERO + MREV]
a = accuracy()
old = {}
for r in rows(R1, "accuracy_all_m2.csv"):
    old.setdefault(r[1], {})[r[2]] = r
val = [p for p in a if "data/val/" in p]
stress = [p for p in a if "/acc_" in p]
sc = [p for p in a if "data/scenarios/" in p]
order = lambda ps: sorted(ps, key=lambda p: ("mrev" in p, p))  # noqa: E731

mx, md = not_best(a, 6, "%.1e"), not_best(a, 3, "%.2e")

out = ["""# Results of g-lam 2.0

> **Older versions.** This page is about g-lam 2.0 and EXCALI as of 27 November 2026 (6e51944). EXCALI has been rewritten since and is up to a third
> faster: the current comparison is in [results_v2_1.md](results_v2_1.md).

Every table on this page is written by `tools/report_v2.py` from the raw files in [`results/v2/`](../results/v2) (2.0, December
2026) and `results/` (1.0, November 2026). What changed and why: [version_2.md](version_2.md). How the solvers were chosen, configured
and built: [benchmark_fairness.md](benchmark_fairness.md).

One Apple M2 performance core; Clang 21 or GCC 16.2, `-O3 -mcpu=native`; Fortran solvers by gfortran 16.2. Every solver runs in the
same harness, interleaved in random order. The 1.0 columns are from the 1.0 campaign, on the same machine, sets and harness.

## 1. Speed, one problem per call

Median ns per call. Multi-revolution: both solutions of one M. Bold: fastest in the row. **Read these with the failures in §4**: ivLam1
and ivLam2 decline 65–69% of the longtof and nearsame problems, which is quick.

### Clang

""",
       speed(clang2, clang1, ZERO + MREV, MAIN + SURV, surv),
       "\nEXCALI, ConfluentContour and Fastlambert were timed in the survey harness, about two hours or less apart from the others. Four\nmore solvers (Thorne, Der, Oldenhuis, Exact v22) are only in the raw files; none is faster than g-lam on a set it solves.\n\n### GCC, every solver\n\n"
       "Run after a last change of g-lam that affects only GCC and x86-64 builds ([version_2.md](version_2.md) §2, \"No unpredictable "
       "jumps\"). ivLam1's times vary by up to 19% between runs, all others by at most 5%.\n\n",
       speed(gcc2, gcc1, ZERO + MREV, MAIN),
       "\n## 2. Speed on mission scenarios\n\nClang. `_shuf`: the same problems in random order. Scenarios: [scenarios.md](scenarios.md).\n\n",
       speed(clang2, clang1, scen, ["izzo", "gooding", "ivlam2", "ivlam1_hires", "arora_fat", "mcelreath"]),
       "\n## 3. Derivatives and batches\n\n```\n", open(os.path.join(R2, "timing_extra_m2.txt")).read().strip(),
       "\n```\n\nThe same file for 1.0:\n\n```\n", open(os.path.join(R1, "timing_extra_m2.txt")).read().strip(),
       "\n```\n\nAccuracy of the derivatives against 60-digit differences:\n\n```\n", open(os.path.join(R2, "sensitivities.txt")).read().strip(),
       """
```

## 4. Accuracy

Each cell: largest relative velocity error (failures: error above 1e-8 or unsolved / of these, not explained by the conditioning of the
problem, above max(1e-8, 10 κ)). No number: some problems were unsolved, or errors above 100.

### Problems constructed from known orbits (2.6 million)

""", acc_table(a, order(val), MAIN + SURV, old),
       "\nGooding's solver was not repeated on tof_mrev in the survey harness; its cell is from the main harness.\n\n### Stress sets\n\n",
       acc_table(a, order(stress), MAIN + SURV, old),
       "\n`x_mrev_tight` is ill-posed by design: the time of flight is within rounding of the minimum.\n\n### Mission scenarios\n\n",
       acc_table(a, order(sc), MAIN + SURV, old),
       f"\n### Where another solver is more accurate\n\nAmong all solvers of both harnesses, g-lam 2.0 has the smallest *largest* error on "
       f"{mx[1]} of {mx[2]} sets and the smallest *median* error on {md[1]} of {md[2]}. The others:\n\nLargest error:\n\n", mx[0],
       "\nMedian error:\n\n", md[0],
       "\n## 5. Error against the conditioning floor\n\nError divided by κ, the change of the exact answer when one input moves by one unit in the last "
       "place, on all 3,735,725 constructed solutions.\n\nVersion 2.0:\n\n", open(os.path.join(R2, "kappa_ratio.txt")).read().strip(),
       "\n\nVersion 1.0:\n\n", "\n".join(l for l in open(os.path.join(R1, "kappa_ratio.txt")).read().split("\n") if l.startswith("|")), "\n"]
open(os.path.join(ROOT, "docs", "results_v2.md"), "w").write("".join(out))

# summary for the text
wins = lambda t, c: (sum(d["g-lam"] == min(d.values()) for d in t.values()), len(t))  # noqa: E731
print("clang fastest", wins(clang2, 0), "gcc fastest", wins(gcc2, 0))
for lab, t2, t1 in (("clang", clang2, clang1), ("gcc", gcc2, gcc1)):
    print(lab, {s: round(100 * (1 - d["g-lam"] / t1[s]["g-lam"])) for s, d in t2.items() if s in t1})
    print(lab, "not fastest:", {s: (d["g-lam"], min((v, k) for k, v in d.items())) for s, d in t2.items() if d["g-lam"] > min(d.values())})
for lab, ps in (("val", val), ("stress", stress), ("scen", sc)):
    tot = {}
    for p in ps:
        for s, r in a[p].items():
            x = tot.setdefault(s, [0, 0, 0]); x[0] += int(r[7]); x[1] += max(0, int(r[10])); x[2] += int(r[8])
    print(lab, {s: tuple(v) for s, v in sorted(tot.items(), key=lambda kv: kv[1][1])})
