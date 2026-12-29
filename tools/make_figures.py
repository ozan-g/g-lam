"""Draw the figures in docs/figures/ from the raw result files, so every mark comes mechanically
from results/.

    python tools/make_figures.py            # writes docs/figures/*.png and *.svg

g-lam is version 2.1, called through its C library. Inputs:
  results/v21/compare_time_{a,b,c}.csv, compare_time_ivlam1.csv   every solver timed in one run (validation/v21/compare.sh);
                                       each solver, g-lam included, gets its best median of the program layouts
  results/v21/compare_accuracy.csv     g-lam 2.1 and EXCALI 5eea3af
  results/v2/accuracy_all_m2.csv, survey_acc.csv   the other solvers, whose code is unchanged since
  results/v21/kappa_ratio.txt, timing_m2.txt; results/v2/sensitivities.txt, timing_extra_m2.txt (derivatives: the code of 2.0)
Needs matplotlib.
"""
import csv
import math
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results", "v2")
R21 = os.path.join(ROOT, "results", "v21")
OUT = os.path.join(ROOT, "docs", "figures")

NAMES = {"g-lam": "g-lam2", "izzo": "Izzo", "gooding": "Gooding", "ivlam2": "ivLam2", "ivlam1": "ivLam1",
         "mcelreath": "McElreath", "arora_fat": "Arora", "avanzini": "Avanzini", "vallado": "Vallado",
         "battin": "Battin", "gauss": "Gauss", "excali": "EXCALI", "fastlambert": "Fastlambert", "ccs": "ConfluentContour"}
# Whose code was run, where it is not the authors' own program (docs/benchmark_fairness.md)
ORIGIN = {"izzo": "port of ESA's kep3", "gooding": "port of the Fortran toolkit's", "mcelreath": "port of lamberthub's",
          "arora_fat": "Fortran toolkit's version", "avanzini": "port of lamberthub's", "gauss": "port of lamberthub's",
          "vallado": "port of Vallado's code", "battin": "port of Vallado's code"}
ONE_BRANCH = ("excali", "ccs")  # return one multi-revolution solution per call: two calls for both
ALIAS = {"ivlam1_hires": "ivlam1"}

# Colours: g-lam is highlighted (blue); EXCALI, the one other solver with no failures, has the second
# categorical hue (orange); every other solver is the same recessive grey.
GLAM = "#2a78d6"
EXC = "#eb6834"
OTHER = "#8f8d86"
OTHER_LIGHT = "#c9c7bf"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#7a7973"
GRID = "#e6e5e0"
SURFACE = "#ffffff"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 10.5, "axes.titlesize": 13, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "axes.axisbelow": True, "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE, "svg.fonttype": "none", "xtick.major.size": 0, "ytick.major.size": 0,
})


def short(path):
    s = path.split("/")[-1].replace(".bin", "")
    return s.replace("acc_", "").replace("_acc", "").replace("time_", "")


def load_accuracy():
    """{set: {solver: (fails, n, fails_beyond_10kappa)}} for every set in the accuracy file."""
    t = {}
    for r in csv.reader(open(os.path.join(RES, "accuracy_all_m2.csv"))):
        if len(r) < 11 or r[0] == "compiler" or r[2] == "g-lam":
            continue
        t.setdefault((r[1], short(r[1])), {})[ALIAS.get(r[2], r[2])] = (int(r[7]), int(r[8]), int(r[10]))
    for path, names in ((os.path.join(RES, "survey_acc.csv"), ("fastlambert", "ccs")),
                        (os.path.join(R21, "compare_accuracy.csv"), ("g-lam", "excali"))):
        for r in csv.reader(open(path)):
            if len(r) >= 11 and r[2] in names and (r[1], short(r[1])) in t:
                t[(r[1], short(r[1]))][r[2]] = (int(r[7]), int(r[8]), int(r[10]))
    return t


def load_timing():
    """{set: {solver: ns}}: the best median of each solver over the program layouts, g-lam by the same rule."""
    t = {}
    for v in ("a", "b", "c", "ivlam1"):
        for r in csv.reader(open(os.path.join(R21, f"compare_time_{v}.csv"))):
            if len(r) >= 7:
                d, k, x = t.setdefault(short(r[1]), {}), ALIAS.get(r[2], r[2]), float(r[4])
                d[k] = min(x, d.get(k, x))
    return t


SHOWN = lambda d: {s: v for s, v in d.items() if s in NAMES}  # noqa: E731  leaves out variants (g-lam_headers, ccs_api, ...)


def colour(s, light=False):
    if s == "g-lam":
        return GLAM
    if s == "excali":
        return EXC
    return OTHER_LIGHT if light else OTHER


def ink(s):
    return GLAM if s == "g-lam" else ("#b8481c" if s == "excali" else INK2)


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=200, bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)
    print("wrote", name)


def subtitle(ax, text, y=1.02):
    ax.text(0, y, text, transform=ax.transAxes, color=INK2, fontsize=10, va="bottom", ha="left")


# ------------------------------------------------------------------------------------------------
def totals_constructed(acc):
    """Per solver over the constructed families (data/val/): failures beyond max(1e-8, 10 kappa)
    or unsolved, and the number of problems attempted."""
    tot = {}
    for (path, _), d in acc.items():
        if "data/val/" not in path:
            continue
        for s, (fails, n, k10) in d.items():
            a = tot.setdefault(s, [0, 0])
            a[0] += k10 if k10 >= 0 else fails
            a[1] += n
    return tot


def fmt_n(n):
    return f"{n / 1e6:.2f} M".replace(".00 M", " M").replace("0 M", " M") if n >= 1e6 else f"{n:,}"


def fig_robustness(tot):
    items = sorted(tot.items(), key=lambda kv: (kv[1][0] / kv[1][1], kv[0] != "g-lam", -kv[1][1]))
    fig, ax = plt.subplots(figsize=(9, 5.2))
    ys = range(len(items))[::-1]
    for y, (s, (f, n)) in zip(ys, items):
        pct = 100 * f / n
        ax.barh(y, pct, height=0.62, color=colour(s), edgecolor=SURFACE, linewidth=0)
        lab = f"0 of {fmt_n(n)}" if f == 0 else f"{f:,} of {fmt_n(n)}  ({pct:.1f}%)"
        ax.text(pct + 0.8, y, lab, va="center", fontsize=9.5, color=ink(s),
                fontweight="bold" if s in ("g-lam", "excali") else "normal")
    ax.set_yticks(list(ys), [NAMES[s] + (f"  ({ORIGIN[s]})" if s in ORIGIN else "") for s, _ in items], fontsize=9.5)
    for t, (s, _) in zip(ax.get_yticklabels(), items):
        if s in ("g-lam", "excali"):
            t.set_color(ink(s)); t.set_fontweight("bold")
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of attempted problems: wrong beyond max(1e-8, 10 × conditioning floor), or no answer")
    ax.grid(axis="y", visible=False)
    ax.set_title("Failures on 2.6 million problems built from known orbits", pad=26)
    subtitle(ax, "Each problem has a 50-digit reference. Zero-revolution-only solvers were given the "
                 "1.46 M zero-rev problems.")
    fig.text(0.125, -0.06, "Many of these problems are deliberately extreme, and several methods were never meant for them: Gauss's is for "
             "short arcs,\nGooding's three fixed steps are too few at 100 revolutions and more, ivLam declines nearly coincident endpoints. "
             "On ordinary transfers most of these\nsolvers do much better (docs/results_v2.md, main and mission sets).", fontsize=9, color=MUTED, va="top")
    save(fig, "robustness")


def fig_speed_vs_failures(tot, tim):
    main = tim["main"]
    fig, ax = plt.subplots(figsize=(9, 5.6))
    floor_y = 0.02   # where "0 failures" is drawn on the log axis
    pts = []
    for s, (f, n) in tot.items():
        if s not in main:
            continue
        pct = 100 * f / n
        pts.append((s, main[s], pct if f else floor_y))
    for s, x, y in pts:
        g = s in ("g-lam", "excali")
        ax.scatter(x, y, s=110 if g else 60, color=colour(s), edgecolor=SURFACE, linewidth=2, zorder=3)
        dx, ha, dy = (1.12, "left", 1.0)
        if s == "mcelreath":
            dx, ha, dy = (0.9, "right", 0.85)
        if s == "battin":
            dy = 1.12
        if s in ("g-lam", "excali") and y == floor_y:  # both on the 0-failure line: g-lam above, EXCALI below
            dx, ha, dy = (0.93, "left", 1.6) if s == "g-lam" else (1.0, "center", 0.63)
        if s == "fastlambert":
            dy = 1.35
        if s == "izzo":
            dx, dy = 0.9, 0.9
            ha = "right"
        ax.text(x * dx, y * dy, NAMES[s] + (f"  {x:.0f} ns" if g else ""), va="center", ha=ha,
                fontsize=10 if g else 9.5, color=ink(s), fontweight="bold" if g else "normal")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylim(floor_y / 2, 100)
    ax.axhspan(floor_y / 2, floor_y * 2.2, color="#eef4fc", zorder=0)
    ax.text(85000, floor_y, "0 failures", ha="right", va="center", fontsize=9.5, color=INK2)
    yt = [floor_y, 0.1, 1, 10, 100]
    ax.set_yticks(yt, ["0", "0.1%", "1%", "10%", "100%"])
    ax.minorticks_off()
    xt = [50, 100, 200, 500, 1000, 2000, 5000, 20000, 50000]
    ax.set_xticks(xt, [f"{v:,}" for v in xt])
    ax.set_xlim(45, 90000)
    ax.set_xlabel("ns per solve, typical zero-revolution problems (Apple M2, one core, clang -O3); further right is slower")
    ax.set_ylabel("share of the attempted constructed problems failed")
    ax.set_title("Speed against robustness: lower left is better", pad=40)
    subtitle(ax, "Same harness, same compiler and flags, same inputs for every solver. "
                 "g-lam 2.1 through its C library.\nFastlambert: its portable version; its fast AVX-512 version cannot run on this machine.", y=1.01)
    save(fig, "speed_vs_failures")


def fig_speed_by_set(tim, acc):
    fail = {}
    for (path, name), d in acc.items():
        if "data/acc_" in path:
            fail[name] = {s: 100 * (k if k >= 0 else f) / n for s, (f, n, k) in d.items()}
    order = ["main", "hyperbolic", "nearpara", "longtof", "near0", "near180", "near360", "nearsame",
             "mrev1", "mrev5", "mrev20", "mrev100", "mrev1000", "mrev100000"]
    label = {"main": "typical (zero-rev)", "hyperbolic": "hyperbolic", "nearpara": "near-parabolic",
             "longtof": "very long TOF", "near0": "transfer angle ≈ 0°", "near180": "≈ 180°", "near360": "≈ 360°",
             "nearsame": "r2 ≈ r1", "mrev1": "multi-rev, M = 1", "mrev5": "M = 5", "mrev20": "M = 20",
             "mrev100": "M = 100", "mrev1000": "M = 1,000", "mrev100000": "M = 100,000"}
    fig, ax = plt.subplots(figsize=(9.5, 7.2))
    rows = [o for o in order if o in tim]
    for i, name in enumerate(rows):
        y = len(rows) - 1 - i
        d, fr = SHOWN(tim[name]), fail.get(name, {})
        g = d["g-lam"]
        clean = {s: v for s, v in d.items() if s != "g-lam" and fr.get(s, 1) == 0}
        any_other = {s: v for s, v in d.items() if s != "g-lam"}
        bc = min(clean, key=clean.get) if clean else None
        ba = min(any_other, key=any_other.get)
        if bc:
            ax.plot([g, clean[bc]], [y, y], color=OTHER_LIGHT, lw=2, zorder=1)
            ax.scatter(clean[bc], y, s=55, color=colour(bc), zorder=2, edgecolor=SURFACE, linewidth=1.5)
            r = clean[bc] / g
            ax.text(max(g, clean[bc]) + 8, y, f"{NAMES[bc]} {clean[bc]:.0f}" +
                    f"   (g-lam2 {r:.2f}× as fast" + (f"; {clean[bc] / tim[name]['g-lam_two_calls']:.2f}× with two calls" if bc in ONE_BRANCH and
                                                     "g-lam_two_calls" in tim[name] else "") + ")",
                    va="center", fontsize=9, color=ink(bc))
        if ba != bc and fr.get(ba, 0) > 0:
            ax.scatter(any_other[ba], y, s=55, facecolor=SURFACE, edgecolor=OTHER, linewidth=1.5, zorder=2)
            ax.text(any_other[ba], y + 0.34, f"{NAMES[ba]} {any_other[ba]:.0f}, fails {fr[ba]:.0f}%",
                    ha="left", va="center", fontsize=8, color=MUTED)
        ax.scatter(g, y, s=80, color=GLAM, zorder=3, edgecolor=SURFACE, linewidth=1.5)
    ax.set_yticks(range(len(rows))[::-1], [label[r] for r in rows])
    ax.axhline(len(rows) - 8.5, color=GRID, lw=1)
    ax.set_xlim(0, 590)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("median ns per problem; multi-rev: both solutions (Apple M2, one core, clang 21 / gfortran 16.2, -O3)")
    ax.set_title("g-lam2 against the fastest solver that fails nothing on each set", pad=54)
    subtitle(ax, "Blue: g-lam2. Filled: the fastest other solver with no failures on that set (orange: EXCALI).\n"
                 "Hollow grey: the fastest other solver outright, where it fails or declines problems. EXCALI returns one multi-rev solution\n"
                 "per call, so it needs two calls; g-lam2 needs one, and is also compared with two.",
             y=1.015)
    save(fig, "speed_by_set")


def fig_multirev(tim):
    Ms = [1, 5, 20, 100, 1000, 100000]
    sol = ["g-lam", "excali", "izzo", "ivlam2", "gooding", "mcelreath"]
    fig, ax = plt.subplots(figsize=(9, 5.2))
    for s in sol:
        ys = [tim[f"mrev{m}"].get(s) for m in Ms]
        g = s in ("g-lam", "excali")
        ax.plot(Ms, ys, color=colour(s), lw=2.6 if g else 1.6, marker="o", ms=6 if g else 4.5,
                markeredgecolor=SURFACE, markeredgewidth=1.2, zorder=3 if g else 2)
        nudge = {"ivlam2": 1.12, "izzo": 0.98, "excali": 0.9}.get(s, 1.0)
        ax.text(Ms[-1] * 1.35, ys[-1] * nudge, f"{NAMES[s]}  {ys[-1]:,.0f} ns", va="center", fontsize=10 if g else 9.5,
                color=ink(s), fontweight="bold" if g else "normal")
    two = [tim[f"mrev{m}"]["g-lam_two_calls"] for m in Ms]
    ax.plot(Ms, two, color=GLAM, lw=1.8, ls=(0, (4, 3)), marker="o", ms=4.5, markeredgecolor=SURFACE, markeredgewidth=1.2, zorder=3)
    ax.text(Ms[-1] * 1.35, two[-1], f"g-lam2, two calls  {two[-1]:,.0f} ns", va="center", fontsize=9.5, color=GLAM)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xticks(Ms, ["1", "5", "20", "100", "1,000", "100,000"])
    yt = [100, 200, 500, 1000, 2000, 10000, 50000]
    ax.set_yticks(yt, [f"{v:,}" for v in yt]); ax.minorticks_off()
    ax.set_xlim(0.7, 1e5 * 1.25)
    ax.set_xlabel("number of complete revolutions M")
    ax.set_ylabel("ns for both solutions of one M")
    ax.set_title("g-lam2's multi-revolution cost stays flat out to 100,000 revolutions", pad=40)
    subtitle(ax, "Apple M2, one core. g-lam2, Izzo, ivLam2, Gooding and McElreath return both solutions from one call; EXCALI needs two,\n"
                 "so g-lam2 is also shown with two (dashed). Gooding's method takes three fixed steps, too few from about M = 100 on.", y=1.01)
    save(fig, "multirev")


def fig_derivatives():
    txt = open(os.path.join(RES, "timing_extra_m2.txt")).read()
    gl = [float(v) for v in re.search(r"^g-lam\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", txt, re.M).groups()]
    iv = [float(v) for v in re.search(r"^ivLam2\s+-\s+([\d.]+)\s+([\d.]+)", txt, re.M).groups()]
    sv = open(os.path.join(RES, "sensitivities.txt")).read()
    sets, gf, ivf = [], [], []
    for m in re.finditer(r"^(sens_\w+): (\d+) solutions \(error.*?\n\s+g-lam .*?failed (\d+)\n\s+ivLam2 .*?failed (\d+)",
                         sv, re.M):
        sets.append(({"zero": "zero-rev", "mrev": "multi-rev", "near_singular": "near-singular", "hyperbolic": "hyperbolic",
                     "tof": "extreme TOF"}[m.group(1).replace("sens_", "")], int(m.group(2))))
        gf.append(int(m.group(3))); ivf.append(int(m.group(4)))
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1, 1.25], "wspace": 0.55})
    lab = ["solve + Jacobian", "solve + Jacobian\n+ Hessian"]
    for i, (g, v) in enumerate(zip(gl[1:], iv)):
        a.barh(i - 0.19, g, height=0.36, color=GLAM)
        a.barh(i + 0.19, v, height=0.36, color=OTHER)
        a.text(g + 20, i - 0.19, f"g-lam2 {g:,.0f}", va="center", fontsize=9.5, color=GLAM, fontweight="bold")
        a.text(v + 20, i + 0.19, f"ivLam2 {v:,.0f}", va="center", fontsize=9.5, color=INK2)
    a.set_yticks([0, 1], lab); a.invert_yaxis(); a.set_xlim(0, 1900); a.grid(axis="y", visible=False)
    a.set_xlabel("ns per call, typical problems")
    a.set_title("Exact derivatives: time", pad=10)
    y = range(len(sets))
    for i, ((n, cnt), g, v) in enumerate(zip(sets, gf, ivf)):
        b.barh(i - 0.19, max(g, 0), height=0.36, color=GLAM)
        b.barh(i + 0.19, v, height=0.36, color=OTHER)
        b.text(max(g, 0) + 40, i - 0.19, f"g-lam2 {g}", va="center", fontsize=9.5, color=GLAM, fontweight="bold")
        b.text(v + 40, i + 0.19, f"ivLam2 {v:,}", va="center", fontsize=9.5, color=INK2)
    b.set_yticks(list(y), [f"{n}\n({c:,} solutions)" for n, c in sets]); b.invert_yaxis()
    b.set_xlim(0, max(ivf) * 1.25); b.grid(axis="y", visible=False)
    b.set_xlabel("solutions where the derivatives failed or were declined")
    b.set_title("Exact derivatives: failures", pad=10)
    fig.text(0.07, -0.04, "ivLam2 declines very short chords by design: most of its near-singular count. Its first derivatives are the more accurate on "
             "part of the others there\n(docs/limitations.md §5). It was built with gfortran; its author uses Intel Fortran. g-lam's derivative code is unchanged since 2.0.",
             fontsize=9, color=MUTED, va="top")
    fig.suptitle("First and second derivatives, checked against 60-digit references", x=0.07, ha="left",
                 fontsize=13, fontweight="bold", y=1.04)
    save(fig, "derivatives")


def fig_error_vs_floor():
    rows = []
    for line in open(os.path.join(R21, "kappa_ratio.txt")):
        p = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(p) == 6 and p[0] not in ("family", "---") and not p[0].startswith("-"):
            rows.append((p[0].replace("*", ""), int(p[1].replace(",", "")), *map(float, p[2:])))
    label = {"zero": "zero-rev", "hyperbolic": "hyperbolic", "tof_zero": "extreme TOF, zero-rev",
             "near_singular_zero": "near-singular, zero-rev", "mrev": "multi-rev", "tof_mrev": "extreme TOF, multi-rev",
             "near_singular_mrev": "near-singular, multi-rev", "all": "all 3.7 M solutions"}
    fig, ax = plt.subplots(figsize=(9, 4.8))
    n = len(rows)
    for i, (fam, cnt, med, p99, p999, mx) in enumerate(rows):
        y = n - 1 - i
        ax.plot([med, mx], [y, y], color="#b7d3f6", lw=6, solid_capstyle="round", zorder=1)
        ax.scatter([med], [y], s=70, color=GLAM, zorder=3, edgecolor=SURFACE, linewidth=1.5)
        ax.scatter([p999], [y], s=40, color="#1c5cab", marker="|", linewidth=2.2, zorder=3)
        ax.scatter([mx], [y], s=40, color="#104281", marker="D", zorder=3, edgecolor=SURFACE, linewidth=1)
        ax.text(mx * 1.25, y, f"max {mx:g}×", va="center", fontsize=9, color=INK2)
    ax.axvline(10, color="#d03b3b", lw=1.2, ls=(0, (4, 3)), zorder=0)
    ax.text(10 * 1.06, -0.75, "10 × κ: an error past this line is a failure only if it is also above 1e-8",
            fontsize=8.5, color="#a62f2f", va="center")
    ax.axvline(1, color=INK2, lw=0.8, zorder=0)
    ax.set_xscale("log"); ax.set_xlim(0.05, 300); ax.set_ylim(-1.2, n - 0.5)
    ax.set_xticks([0.1, 1, 10, 100], ["0.1×", "1×", "10×", "100×"]); ax.minorticks_off()
    ax.set_yticks(range(n)[::-1], [f"{label.get(r[0], r[0])}" for r in rows])
    for t, r in zip(ax.get_yticklabels(), rows):
        if r[0] == "all":
            t.set_fontweight("bold")
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("g-lam2 error ÷ the problem's own conditioning floor κ (what a 1-ulp change of the input causes)")
    ax.set_title("g-lam2's error tracks the limit set by double-precision inputs", pad=40)
    subtitle(ax, "Dot: median. Bar: 99.9th percentile. Diamond: maximum. Every error above 10× κ is below 1.1e-15, so none is a "
                 "failure.\nMedians of the two near-singular families are below 0.01 (off the axis).", y=1.01)
    save(fig, "error_vs_floor")


def fig_scale(tot, tim):
    glam_n = tot["g-lam"][1]
    mr = [tim[f"mrev{m}"]["g-lam"] for m in (1, 5, 20, 100, 1000, 100000)]
    thr = re.findall(r"^main 2\.1\.0 (\d+) threads: ([\d.]+) M/s", open(os.path.join(R21, "timing_m2.txt")).read(), re.M)
    scen = [r for r in csv.reader(open(os.path.join(R21, "compare_accuracy.csv"))) if "scenarios" in r[1] and r[2] == "g-lam" and int(r[8])]
    assert all(int(r[7]) == 0 == int(r[10]) for r in scen) and tot["g-lam"][0] == 0
    tiles = [
        ("2.6 M", "problems built from known orbits,\neach with a 50-digit reference"),
        ("3.7 M", "solutions checked, from zero\nto 100 million revolutions"),
        ("0", "failures beyond the conditioning floor\non all 2.6 M problems"),
        (f"{tim['main']['g-lam']:.0f} ns", "per solve on typical problems\n(Apple M2, one core)"),
        (f"{min(mr):.0f}–{max(mr):.0f} ns", "per multi-revolution call, both\nsolutions, M = 1 to 100,000"),
        ("55,000", "derivative checks, first and\nsecond order: 0 failures"),
        (str(len(scen)), "real-body mission scenario sets:\n0 failures"),
        (f"{float(thr[-1][1]):.0f} M/s", f"zero-revolution batch throughput\non {thr[-1][0]} threads"),
    ]
    assert glam_n >= 2_000_000
    fig = plt.figure(figsize=(12, 4.6))
    cols = 4
    for i, (big, small) in enumerate(tiles):
        r, c = divmod(i, cols)
        x0, y0 = 0.02 + c * 0.245, 0.53 - r * 0.47
        fig.patches.append(plt.Rectangle((x0, y0), 0.23, 0.41, transform=fig.transFigure, facecolor="#f6f9fe",
                                         edgecolor="#d6e4f7", linewidth=1))
        fig.text(x0 + 0.018, y0 + 0.25, big, fontsize=30, fontweight="bold", color=GLAM if big in ("0",) else INK,
                 va="center")
        fig.text(x0 + 0.018, y0 + 0.09, small, fontsize=10, color=INK2, va="center", linespacing=1.35)
    fig.text(0.02, 1.0, "g-lam2 at a glance (version 2.1, C library and Python)", fontsize=15, fontweight="bold", color=INK, va="bottom")
    save(fig, "at_a_glance")


def fig_vs_excali(tim):
    """g-lam against EXCALI, the other solver with no failures: speed on every timing set, and the
    worst error on every constructed family (2.6 M problems)."""
    order = ["main", "hyperbolic", "nearpara", "longtof", "near0", "near180", "near360", "nearsame",
             "mrev1", "mrev5", "mrev20", "mrev100", "mrev1000", "mrev100000"]
    label = {"main": "typical (zero-rev)", "hyperbolic": "hyperbolic", "nearpara": "near-parabolic",
             "longtof": "very long TOF", "near0": "angle ≈ 0°", "near180": "≈ 180°", "near360": "≈ 360°",
             "nearsame": "r2 ≈ r1", "mrev1": "multi-rev, M = 1", "mrev5": "M = 5", "mrev20": "M = 20",
             "mrev100": "M = 100", "mrev1000": "M = 1,000", "mrev100000": "M = 100,000"}
    err = {}
    for r in csv.reader(open(os.path.join(R21, "compare_accuracy.csv"))):
        if len(r) >= 11 and r[2] in ("g-lam", "excali"):
            err.setdefault(short(r[1]), {})[r[2]] = (float(r[5]), float(r[6]))  # p99.9, max
    fams = [("zero", "zero-rev (1 M)"), ("hyperbolic", "hyperbolic (200 k)"), ("tof_zero", "extreme TOF, zero-rev"),
            ("mrev", "multi-rev (1 M)"), ("tof_mrev", "extreme TOF, multi-rev"),
            ("near_singular_zero", "near-singular, zero-rev"), ("near_singular_mrev", "near-singular, multi-rev")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 6.4), gridspec_kw={"width_ratios": [1.1, 1], "wspace": 0.62})
    rows = [o for o in order if o in tim and "excali" in tim[o]]
    for i, o in enumerate(rows):
        y = len(rows) - 1 - i
        g, e = tim[o]["g-lam"], tim[o]["excali"]
        a.plot([g, e], [y, y], color=OTHER_LIGHT, lw=2, zorder=1)
        a.scatter(g, y, s=70, color=GLAM, zorder=3, edgecolor=SURFACE, linewidth=1.5)
        a.scatter(e, y, s=70, color=EXC, zorder=3, edgecolor=SURFACE, linewidth=1.5)
        lab = f"{e / g:.2f}×"
        if "g-lam_two_calls" in tim[o]:
            g2 = tim[o]["g-lam_two_calls"]
            a.scatter(g2, y, s=55, facecolor=SURFACE, edgecolor=GLAM, linewidth=1.8, zorder=3)
            lab = f"{e / g2:.2f}×  ({lab} with one call)"
        a.text(max(g, e) + 10, y, lab, va="center", fontsize=9.5, color=INK2)
    a.set_yticks(range(len(rows))[::-1], [label[o] for o in rows])
    a.axhline(len(rows) - 8.5, color=GRID, lw=1)
    a.set_xlim(0, 540); a.grid(axis="y", visible=False)
    a.set_xlabel("median ns; multi-rev: both solutions\n(hollow: g-lam2 with two calls, as EXCALI needs)")
    a.set_title("Speed: EXCALI's time ÷ g-lam2's", pad=10)
    n = len(fams)
    for i, (k, lab) in enumerate(fams):
        y = n - 1 - i
        for s2, dy in (("g-lam", 0.17), ("excali", -0.17)):
            p999, mx = err[k][s2]
            b.plot([p999, mx], [y + dy, y + dy], color=colour(s2), lw=2, alpha=0.35, zorder=1)
            b.scatter([p999], [y + dy], s=30, color=colour(s2), marker="|", linewidth=2.2, zorder=3)
            b.scatter([mx], [y + dy], s=44, color=colour(s2), marker="D", zorder=3, edgecolor=SURFACE, linewidth=1)
            b.text(mx * 1.6, y + dy, f"{mx:.1e}".replace("e-0", "e-"), va="center", fontsize=8.5, color=ink(s2))
    b.axvline(1e-8, color="#d03b3b", lw=1.1, ls=(0, (4, 3)), zorder=0)
    b.text(1.25e-8, n - 0.45, "1e-8", fontsize=8.5, color="#a62f2f", va="center")
    b.set_xscale("log"); b.set_xlim(1e-15, 1e-2); b.set_ylim(-0.6, n - 0.2)
    b.set_yticks(range(n)[::-1], [lab for _, lab in fams]); b.grid(axis="y", visible=False); b.minorticks_off()
    b.set_xlabel("relative velocity error (bar: 99.9th percentile, diamond: worst case)")
    b.set_title("Accuracy on the 2.6 M constructed problems", pad=10)
    fig.text(0.55, -0.02, "Near-singular sets are ill-conditioned by construction; both solvers stay inside 10 × κ there.",
             fontsize=9, color=MUTED, va="top")
    fig.suptitle("g-lam2 (blue) and EXCALI (orange), the two solvers with no failure on all 2.6 M constructed problems", x=0.07, ha="left",
                 fontsize=13, fontweight="bold", y=1.05)
    fig.text(0.07, 1.0, "EXCALI: Abdelkhalik lab, version of 22 December 2026 (5eea3af), under active development. Apple M2, one core. On the stress sets EXCALI has failures\n"
             "in 3 of 29, one of them ill-posed by design; g-lam2 has none (docs/results_v2_1.md).", fontsize=10, color=INK2, va="top")
    save(fig, "vs_excali")


if __name__ == "__main__":
    acc = load_accuracy()
    tim = load_timing()
    tot = totals_constructed(acc)
    for s, (f, n) in sorted(tot.items(), key=lambda kv: kv[1][0]):
        print(f"  {NAMES[s]:10s} {f:>9,} of {n:>9,}")
    fig_scale(tot, tim)
    fig_robustness(tot)
    fig_speed_vs_failures(tot, tim)
    fig_speed_by_set(tim, acc)
    fig_multirev(tim)
    fig_derivatives()
    fig_error_vs_floor()
    fig_vs_excali(tim)
