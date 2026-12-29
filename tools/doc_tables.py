"""Fill the tables of the documents from the result files, between the lines  <!-- table NAME -->  and  <!-- end -->.

    python tools/doc_tables.py          writes docs/results_v2_1.md (tools/report_v21.py) and every marked table
    python tools/doc_tables.py --check  changes nothing; fails if a document does not show the current results
"""
import csv
import glob
import os
import re
import sys

import report_v21 as R  # also rewrites docs/results_v2_1.md

ROOT, acc, NAME = R.ROOT, R.acc, dict(R.NAME)
NAME.update({"fex_oldenhuis": "FEX-Lambert", "lh_thorne": "Thorne (lamberthub)", "lh_der": "Der (lamberthub)", "exact_v22": "Exact v2.2"})
full = {p: dict(d) for p, d in acc.items()}  # all solvers, those of the survey included
for r in csv.reader(open(os.path.join(R.R2, "survey_acc.csv"))):
    if len(r) >= 11 and r[2] in ("fex_oldenhuis", "lh_thorne", "lh_der", "exact_v22") and int(r[8]):
        full.setdefault(r[1], {})[r[2]] = r
MAIN = ["g-lam", "excali", "ccs", "fastlambert", "izzo", "ivlam2", "ivlam1", "gooding", "arora_fat", "mcelreath", "vallado", "battin", "avanzini", "gauss"]


def cell(r):
    if r is None:
        return "—"
    m, f = float(r[6]), int(r[7])
    b = min(f, max(0, int(r[10])))
    return ((f"{m:.1e} " if m < 100 else "") + (f"({f:,} / {b:,})" if f else "")).strip() or "—"


def table(head, rows):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(map(str, r)) + " |" for r in rows])


def accuracy(paths, solvers, label=R.short):
    solvers = [k for k in solvers if any(k in full[p] for p in paths)]
    return table(["set", "n"] + [NAME[k] for k in solvers], [[label(p), f"{int(full[p]['g-lam'][8]):,}"] + [cell(full[p].get(k)) for k in solvers] for p in paths])


val = [f"data/val/{s}.bin" for s in ("zero", "hyperbolic", "tof_zero", "near_singular_zero", "mrev", "tof_mrev", "near_singular_mrev")]
scen = sorted((p for p in acc if R.group(p) == "scen"), key=lambda p: ("mrev" in p, p))
scen = [p for p in scen if "cislunar_mrev" not in p]
ext = [f"data/acc_x_{s}.bin" for s in ("ultralong", "ultrafast", "ratio", "sigma_tiny", "mrev_hugeM", "mrev_edge", "mrev_tight")]
BENCH = ["main", "hyperbolic", "nearpara", "longtof", "near180", "near0", "near360", "nearsame"]
T = {"validation": lambda: accuracy(val, MAIN), "scenarios-accuracy": lambda: accuracy(scen, MAIN), "generalisation": lambda: accuracy(ext, MAIN)}


def kappa():
    return open(os.path.join(R.R21, "kappa_ratio.txt")).read().strip()


def scenario_speed():
    t = {}
    for r in [r for f in ("scenarios", "scenarios_ivlam1") for r in csv.reader(open(os.path.join(R.R21, f"compare_time_{f}.csv")))]:
        k = "ivlam1" if r[2].startswith("ivlam1") else r[2]
        t.setdefault(R.short(r[1]), {}).setdefault(k, []).append(float(r[4]))
    ks = ["g-lam", "g-lam_two_calls", "g-lam_headers", "excali", "ccs", "fastlambert", "izzo", "ivlam2", "ivlam1", "gooding", "arora_fat"]
    rows = []
    for s in sorted(t, key=lambda s: ("mrev" in s, s)):
        b = {k: min(v) for k, v in t[s].items()}
        rows.append([s] + [f"{b[k]:.0f}" if k in b else "—" for k in ks])
    return table(["set"] + [NAME[k] for k in ks], rows)


def fail_rates():
    ks = MAIN
    return table(["set"] + [NAME[k] for k in ks], [[s] + [(lambda r: f"{100 * int(r[7]) / int(r[8]):.1f}".replace("0.0", "0") if int(r[7]) else "0")(full[f"data/acc_{s}.bin"][k]) for k in ks] for s in BENCH])


def survey_totals():
    stress = [p for p in full if R.group(p) == "stress"]
    rows = []
    for k in ["g-lam", "excali", "fastlambert", "ccs", "lh_thorne", "lh_der", "fex_oldenhuis", "exact_v22"]:
        def tot(ps):
            rs = [full[p][k] for p in ps if k in full[p]]
            return sum(max(0, int(r[10])) for r in rs), sum(int(r[8]) for r in rs)
        (a, n), (b, m) = tot(stress), tot(val)
        rows.append([NAME[k], f"{a:,}", f"{n:,}", f"{b:,}", f"{m:,}"])
    return table(["solver", "stress sets: failures", "of", "constructed problems: failures", "of"], rows)


def survey_errors():
    rows = []
    for p in val:
        g, e = full[p]["g-lam"], full[p]["excali"]
        rows.append([R.short(p)] + [f"{float(r[i]):.1e}" for i in (3, 5, 6) for r in (g, e)])
    return table(["set", "median: g-lam", "EXCALI", "99.9%: g-lam", "EXCALI", "largest: g-lam", "EXCALI"], rows)


def survey_speed():
    ks = ["g-lam", "excali", "fastlambert", "ccs", "lh_thorne", "lh_der", "fex_oldenhuis", "exact_v22"]
    t = {}
    for v in "abc":
        for r in csv.reader(open(os.path.join(R.R21, f"compare_time_{v}.csv"))):
            t.setdefault(R.short(r[1]), {}).setdefault(r[2], []).append(float(r[4]))
    return table(["set"] + [NAME[k] for k in ks], [[s] + [f"{min(t[s][k]):,.0f}" if k in t[s] else "—" for k in ks] for s in BENCH + ["mrev1", "mrev100", "mrev100000"]])


# ---------------------------------------------------------------- ablation
def abl():
    t, a = {}, {}
    for r in csv.reader(open(os.path.join(R.R21, "ablation_time.csv"))):
        if r[2].startswith("all"):
            t[r[0], r[1], r[2]] = (float(r[4]), int(r[3]))
        else:
            t[R.short(r[0]), r[1], r[2]] = float(r[3])
    for r in csv.reader(open(os.path.join(R.R21, "ablation_accuracy.csv"))):
        a[R.short(r[0]), r[1]] = r
    return t, a


ABSET = BENCH + ["mrev1", "mrev100", "mrev100000"]


def pct(x, base):
    p = round(100 * (x / base - 1))
    return f"{p:+d}%" if p else "0%"


def abl_speed():
    t, _ = abl()
    rows = []
    for s in ABSET:
        b1, b8 = t[s, "notables", "single"], t[s, "notables", "batch"]
        def d(v, k="single", base=b1):
            x = t[s, v, k]
            return f"{x:.0f} ({pct(x, base)})"
        rows.append([s, f"{t[s, 'full', 'single']:.0f}", f"{b1:.0f}", d("noguess") if "mrev" not in s else "—", d("nocross"), d("nokernel"),
                     f"{t[s, 'full', 'batch']:.0f}", f"{b8:.0f}", d("nolanes", "batch", b8)])
    return table(["set", "**as shipped**", "− tables", "− guess table", "− exact cross product", "− kernel", "batch, **as shipped**", "batch, − tables", "batch, − vector registers"], rows)


def abl_cell(r):
    m, f, b, e = float(r[5]), int(r[6]), int(r[7]), int(r[8])
    s = f"{m:.1e}" if m < 100 else "no answer for some"
    return s + (f" ({f:,} / {b:,})" if f else "") + (f", {e:,} wrong on existence" if e and m < 100 else "")


def abl_acc(vs, heads, sets):
    _, a = abl()
    return table(["set"] + heads, [[s] + [abl_cell(a[s, v]) for v in vs] for s in sets])


def abl_safe_speed():
    t, _ = abl()
    rows = []
    for s in ABSET:
        b = t[s, "nokernel", "single"]
        rows.append([s, f"{b:.0f}"] + [f"{t[s, v, 'single']:.0f} ({pct(t[s, v, 'single'], b)})" for v in ("s_tof", "s_guess", "s_geom", "s_fast", "s_bracket", "s_stop")])
    return table(["set", "safeguarded solver", "S1 time formula", "S2 guess tables", "S3 geometry", "S4 fast path", "R1 bracket", "R2 stopping test"], rows)


def abl_all():
    t, _ = abl()
    n = {"full": "as shipped", "nokernel": "safeguarded solver only", "s_tmin": "the same, without the bound (R4)"}
    return table(["ns per call of `solve_all`", "up to 10 revolutions", "100", "1,000"], [[n[v]] + [f"{t['acc_main', v, f'all{m}'][0]:,.0f}" for m in (10, 100, 1000)] for v in n])


T.update({"kappa": kappa, "scenarios-speed": scenario_speed, "failure-rates": fail_rates, "survey-totals": survey_totals, "survey-errors": survey_errors,
          "survey-speed": survey_speed, "ablation-speed": abl_speed, "ablation-safe-speed": abl_safe_speed, "ablation-all": abl_all,
          "ablation-accuracy": lambda: abl_acc(["full", "notables", "noguess", "nocross", "nonearmin", "nokernel"],
                                               ["as shipped", "− tables", "− guess table", "− exact cross product", "− double-double", "− kernel"],
                                               ["main", "hyperbolic", "near180", "near0", "nearsame", "x_sigma_tiny", "near_singular_zero", "near_singular_mrev", "mrev_nearmin10", "x_mrev_tight"]),
          "ablation-safe-accuracy": lambda: abl_acc(["nokernel", "s_tof", "s_guess", "s_geom", "s_stop"],
                                                    ["safeguarded solver", "S1 time formula", "S2 guess tables", "S3 geometry", "R2 stopping test"],
                                                    ["main", "hyperbolic", "nearpara", "near180", "near0", "nearsame", "x_ultrafast", "x_ratio", "near_singular_zero", "mrev1", "mrev_far1", "mrev_nearsame1"])})


def main():
    check, stale, used = "--check" in sys.argv, [], set()
    for f in sorted(glob.glob(os.path.join(ROOT, "docs", "*.md"))):
        s = open(f, encoding="utf-8").read()

        def put(m):
            used.add(m[1])
            return f"<!-- table {m[1]} -->\n{T[m[1]]()}\n<!-- end -->"
        n = re.sub(r"<!-- table ([\w-]+) -->\n.*?<!-- end -->", put, s, flags=re.S)
        if n != s:
            stale.append(os.path.basename(f))
            if not check:
                open(f, "w", encoding="utf-8").write(n)
    print(("stale: " if check else "written: ") + (", ".join(stale) or "nothing"))
    if set(T) - used:
        print("not used in any document:", ", ".join(sorted(set(T) - used)))
    return bool(check and stale)


if __name__ == "__main__":
    sys.exit(main())
