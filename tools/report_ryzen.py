#!/usr/bin/env python3
"""Writes docs/results_ryzen.md from results/ryzen5500/ (the kit of windows/, run on a PC) and the M2 times of results/v21/.
   python tools/report_ryzen.py            --check: only say whether the page is up to date"""
import csv, glob, os, re, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
D = os.path.join(ROOT, "results", "ryzen5500")
ZERO = "main hyperbolic nearpara longtof near180 near0 near360 nearsame".split()
MREV = "mrev1 mrev5 mrev20 mrev100 mrev1000 mrev100000".split()
NAMES = [("g-lam", "g-lam 2.2"), ("g-lam_headers", "g-lam C++ headers"), ("excali", "EXCALI"), ("ccs", "ConfluentContour"), ("fastlambert", "Fastlambert (portable)"),
         ("izzo", "Izzo"), ("ivlam2", "ivLam2"), ("ivlam1_hires", "ivLam1"), ("gooding", "Gooding")]
short = lambda p: re.sub(r"^(time|acc)_|\.bin$", "", p.split("/")[-1])

def times(files):
    t = {}
    for f in files:
        for r in csv.reader(open(f)):
            try: k, x = (short(r[1]), r[2]), float(r[4])
            except (IndexError, ValueError): continue
            t[k] = min(x, t.get(k, 1e99))
    return t

def failures(c):
    """(set, solver) -> (errors above 1e-8 or no answer, problems). survey_acc has the C library of g-lam, accuracy_all its headers."""
    a = {}
    for f in ("accuracy_all", "survey_acc"):
        for r in csv.reader(open(f"{D}/{f}_{c}.csv")):
            if r[0] != "compiler":
                v = "g-lam_headers" if f == "accuracy_all" and r[2] == "g-lam" else r[2]
                a[(short(r[1]), v)] = (int(r[7]), int(r[8]))
    return a

gcc, clang = times([f"{D}/timing_gcc.csv"]), times([f"{D}/timing_clang.csv"])
m2 = times(glob.glob(os.path.join(ROOT, "results/v21/compare_time_[abc].csv")) + [os.path.join(ROOT, "results/v21/compare_time_ivlam1.csv")])
acc = failures("gcc")
best = {k: min(gcc.get(k, 1e99), clang.get(k, 1e99)) for k in set(gcc) | set(clang)}
def bad(s, v):
    f = acc.get((s, "g-lam" if v == "g-lam_two_calls" else v))
    return f is not None and f[0] > 0, f is not None and f[0] > 0.01 * f[1]
def lead(t, s):
    """fastest of the others that solve at least 99% of the set, over g-lam"""
    o = [(x, v) for (q, v), x in t.items() if q == s and not v.startswith("g-lam") and (s, v) in acc and not bad(s, v)[1]]
    x, n = min(o); n = dict(NAMES).get(n, n)
    return x / t[(s, "g-lam")], n
def table(sets, cols, t):
    out = ["| set | " + " | ".join(n for _, n in cols) + " |", "|---" * (len(cols) + 1) + "|"]
    for s in sets:
        out.append(f"| {s} | " + " | ".join((f"{t[(s, v)]:.0f}" + ("†" if bad(s, v)[0] else "")) if (s, v) in t else "—" for v, _ in cols) + " |")
    return "\n".join(out)
def extra(c):
    s = open(f"{D}/timing_extra_{c}.txt").read()
    g = re.search(r"^g-lam +([\d.]+) +([\d.]+) +([\d.]+)", s, re.M).groups(); i = re.search(r"^ivLam2 +- +([\d.]+) +([\d.]+)", s, re.M).groups()
    th = re.findall(r"^ +(\d+) +([\d.]+)$", s.split("all hardware threads")[1], re.M)
    return [float(x) for x in g], [float(x) for x in i], {int(a): float(b) for a, b in th}

def page():
    sets = ZERO + MREV
    lw, lm = [lead(best, s) for s in sets], [lead(m2, s) for s in sets]
    assert min(x for x, _ in lw) > 1 and min(x for x, _ in lm) > 1
    tot = {}
    for c in ("gcc", "clang"):
        for (s, v), (f, n) in failures(c).items():
            a = tot.setdefault(v, {}).setdefault(c, [0, 0, 0]); a[0] += f; a[1] += n; a[2] += 1
    rows = [(v, tot[v]) for v in ("g-lam", "g-lam_headers", "excali", "ccs", "izzo", "gooding", "ivlam2", "fastlambert", "ivlam1_hires") if v in tot]
    nm = dict(NAMES); eg, ec = extra("gcc"), extra("clang")
    o = []
    o.append(f"""# g-lam 2.2 next to other solvers on an AMD Ryzen

Written by `tools/report_ryzen.py` from [`results/ryzen5500/`](../results/ryzen5500/README.md): one run of the benchmark kit in [`windows/`](../windows/README.md) on 31 December 2026.
The comparison on an Apple M2, with more solvers and more explanation, is [results_v2_1.md](results_v2_1.md).

**In short:** on this computer too, g-lam is the fastest on all {len(sets)} timing sets among the solvers that solve at least 99% of the set, {min(x for x, _ in lw):.1f} to {max(x for x, _ in lw):.1f} times
faster than the next one (on the M2: {min(x for x, _ in lm):.1f} to {max(x for x, _ in lm):.1f} times). First derivatives are the exception: there ivLam2 is a little faster in the GCC build (§3).

## How to read this page

- **The computer.** An AMD Ryzen 5 5500 (6 cores, Zen 3) with Windows 10, at home, not a shared server. Timing ran on one processor. It is one AMD model; **no Intel processor has been measured.**
- **Two builds,** GCC 16.2 and Clang 23.1.5, both `-O3 -march=native`; the Fortran solvers by gfortran in both. Every solver, g-lam included, gets the better median of the two
  builds, each linked in two layouts (ivLam1: one).
- **Do not read the M2 and Ryzen columns as a comparison of the two chips:** compilers and program layouts differ.
- **Single calls only.** The batch functions of the other solvers, and Fastlambert's AVX-512 mode (which this processor does not have), were not timed.
- **Versions of the other solvers** as on the M2; EXCALI's is that of 22 December 2026 (5eea3af). EXCALI was changed on 30 December 2026 (8662799), after these measurements. Its authors report 16–23% less time per `excali_solve` call on an Apple M1 Pro, and it can now return first derivatives. We have not measured that version.
- **Another program** was busy on another core during the first half hour of the GCC timing. Every time is a median of 9 repetitions.
- † has failures on that set (§2). A solver that declines a problem returns quickly, so its time is then no measure.

## 1. Speed

Median nanoseconds per problem.

### Zero revolutions

{table(ZERO, NAMES, best)}

### Multiple revolutions: both solutions of one M

EXCALI and ConfluentContour return one solution per call, so they need two calls; "two calls" is the like-for-like column for them, and there g-lam is {min(best[(s, 'excali')] / best[(s, 'g-lam_two_calls')] for s in MREV):.1f} times faster than EXCALI.

{table(MREV, [NAMES[0], ("g-lam_two_calls", "g-lam 2.2, two calls")] + [x for x in NAMES[1:] if x[0] not in ("fastlambert", "ivlam1_hires")], best)}

### The two builds, and the lead over the next solver

| set | g-lam, GCC | g-lam, Clang | next best on the Ryzen | lead on the Ryzen | lead on the M2 |
|---|---|---|---|---|---|""")
    for s, a, b in zip(sets, lw, lm):
        o.append(f"| {s} | {gcc[(s, 'g-lam')]:.0f} | {clang[(s, 'g-lam')]:.0f} | {a[1]} | {a[0]:.1f}× | {b[0]:.1f}× |")
    o.append(f"""
For multiple revolutions the lead is that of one call returning both solutions. Clang's build of g-lam is slower than GCC's without revolutions, and faster with them.

## 2. Failures

Errors above 1e-8, or no answer. The stress sets and the mission scenarios: 50 sets with {tot['g-lam']['gcc'][1]:,} problems. The 2.6 million constructed problems were not
part of this run; they were checked on another Windows machine ([`results/windows_github/`](../results/windows_github/README.md)).

| | problems | GCC | Clang |
|---|---|---|---|""")
    for v, a in rows:
        b = "**" if v.startswith("g-lam") else ""
        o.append(f"| {b}{'g-lam 2.2' if v == 'g-lam' else nm[v]}{b} | {a['gcc'][1]:,} | {b}{a['gcc'][0]:,}{b} | {b}{a['clang'][0]:,}{b} |")
    o.append(f"""
Many of the other solvers' failures lie in the stress sets, outside what they were made for. Fastlambert and ivLam1 were given only the problems without revolutions.

**Unit tests:** all 42 pass in the GCC build. In the Clang build of 2.2.0 two of 42 failed, both the same check; fixed in 2.2.1: see [limitations.md](limitations.md) §3, "Threads in one Clang kit for Windows".

## 3. Derivatives and batches

Nanoseconds per solve with derivatives, problems without revolutions:

| | first order, GCC | Clang | first and second order, GCC | Clang |
|---|---|---|---|---|
| g-lam | {eg[0][1]:.0f} | **{ec[0][1]:.0f}** | **{eg[0][2]:,.0f}** | **{ec[0][2]:,.0f}** |
| ivLam2 | **{eg[1][0]:.0f}** | {ec[1][0]:.0f} | {eg[1][1]:,.0f} | {ec[1][1]:,.0f} |

g-lam's batch function, million problems per second (no other solver's batch function was timed):

| threads | {' | '.join(map(str, eg[2]))} |
|{'---|' * (len(eg[2]) + 1)}
| GCC | {' | '.join(f'{x:.0f}' for x in eg[2].values())} |
| Clang | {' | '.join(f'{x:.0f}' for x in ec[2].values())} |

## 4. Where g-lam is slower here

- **First derivatives, GCC build:** {eg[0][1]:.0f} ns against ivLam2's {eg[1][0]:.0f}.
- **Outside the tables.** On the longest flights with revolutions a solve takes up to about 950 ns where EXCALI takes 222 (`table_cost_gcc.txt`; the M2 shows the same pattern, [generalisation.md](generalisation.md) §5).
""")
    return "\n".join(o)

if __name__ == "__main__":
    out = os.path.join(ROOT, "docs", "results_ryzen.md"); new = page()
    if "--check" in sys.argv:
        same = os.path.exists(out) and open(out).read() == new
        print("docs/results_ryzen.md: up to date" if same else "docs/results_ryzen.md: STALE"); sys.exit(0 if same else 1)
    open(out, "w").write(new); print("written")
