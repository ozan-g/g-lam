"""Render result files as the markdown tables used in the documentation, so that every number in
the docs comes mechanically from a result file.

  python tools/report_tables.py accuracy results/accuracy_all_m2.csv <set-substring>... [--solvers a,b,c]
  python tools/report_tables.py timing   results/timing_same_m2.csv  <compiler-substring> <set-substring>...

accuracy: one row per set; each cell "max (fails / beyond 10 kappa)".
timing:   one row per set; each cell the median ns per call (IQR in the CSV).
"""
import csv
import sys

DEFAULT = ["g-lam", "izzo", "gooding", "ivlam2", "ivlam1", "mcelreath", "arora_fat", "avanzini", "vallado", "battin", "gauss"]
NAMES = {"g-lam": "g-lam", "izzo": "Izzo", "gooding": "Gooding", "ivlam2": "ivLam2", "ivlam1": "ivLam1",
         "mcelreath": "McElreath", "arora_fat": "Arora (toolkit)", "avanzini": "Avanzini", "vallado": "Vallado",
         "battin": "Battin", "gauss": "Gauss"}


ALIAS = {"ivlam1_hires": "ivlam1"}   # the harness labels ivLam1 by its coefficient file


def short(path):
    s = path.split("/")[-1].replace(".bin", "")
    return s.replace("acc_", "").replace("_acc", "").replace("time_", "")


def accuracy(path, sets, solvers):
    rows = [r for r in csv.reader(open(path)) if len(r) >= 11 and r[0] != "compiler"]
    table = {}
    for r in rows:
        name = short(r[1])
        if not any(s in r[1] for s in sets):
            continue
        mx, fails, n, ex, k10 = r[6], int(r[7]), int(r[8]), int(r[9]), int(r[10])
        table.setdefault(name, {})[ALIAS.get(r[2], r[2])] = (mx, fails, n, ex, k10)
    out = ["| set | n | " + " | ".join(NAMES.get(s, s) for s in solvers) + " |",
           "|---|---|" + "---|" * len(solvers)]
    for name, d in table.items():
        n = max(v[2] for v in d.values()) if d else 0
        cells = []
        for s in solvers:
            if s not in d:
                cells.append("—")
                continue
            mx, fails, nn, ex, k10 = d[s]
            k = "" if k10 < 0 else f" / {k10}"
            cells.append(f"{float(mx):.1e} ({fails}{k})" if mx not in ("nan", "inf") else f"({fails}{k})")
        out.append(f"| {name} | {n} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def timing(path, comp, sets, solvers):
    rows = [r for r in csv.reader(open(path)) if len(r) >= 7 and r[0] != "compiler" and comp in r[0]]
    table = {}
    for r in rows:
        if any(s in r[1] for s in sets):
            table.setdefault(short(r[1]), {})[ALIAS.get(r[2], r[2])] = float(r[4])
    out = ["| set | " + " | ".join(NAMES.get(s, s) for s in solvers) + " |", "|---|" + "---|" * len(solvers)]
    for name, d in table.items():
        best = min(d.values()) if d else None
        cells = [("**%.0f**" if d.get(s) == best else "%.0f") % d[s] if s in d else "—" for s in solvers]
        out.append(f"| {name} | " + " | ".join(cells) + " |")
    return "\n".join(out)


if __name__ == "__main__":
    args = sys.argv[1:]
    solvers = DEFAULT
    if "--solvers" in args:
        i = args.index("--solvers"); solvers = args[i + 1].split(","); del args[i:i + 2]
    if args[0] == "accuracy":
        print(accuracy(args[1], args[2:], solvers))
    else:
        print(timing(args[1], args[2], args[3:], solvers))
