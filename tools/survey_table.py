import csv, sys
rows = list(csv.reader(open(sys.argv[1])))
key = lambda r: r[1].split("/")[-1].replace("acc_", "").replace(".bin", "")
sets, solv = [], []
for r in rows:
    if key(r) not in sets: sets.append(key(r))
    if r[2] not in solv: solv.append(r[2])
d = {(key(r), r[2]): r for r in rows}
for title, col in (("FAILS beyond max(1e-8,10 kappa) or unsolved (+ existence errors on mrev)", None), ("MAX ERROR", 6)):
    print(title); print(f"{'set':16s}{'n':>6s}" + "".join(f"{s:>10s}" for s in solv))
    tot = {s: 0 for s in solv}
    for st in sets:
        line = f"{st:16s}{d[(st, 'g-lam')][8]:>6s}"
        for s in solv:
            r = d.get((st, s))
            if not r: line += f"{'-':>10s}"; continue
            if col is None:
                v = int(r[10])
                tot[s] += v; line += f"{v:>10d}"
            else: line += f"{float(r[col]):>10.1e}"
        print(line)
    if col is None: print(f"{'TOTAL':22s}" + "".join(f"{tot[s]:>10d}" for s in solv))
    print()

# timing table (min ns over reps), if a time file is given
if len(sys.argv) > 2:
    T = list(csv.reader(open(sys.argv[2])))
    tk = lambda r: r[1].split("/")[-1].replace("time_", "").replace(".bin", "")
    tsets, tsolv = [], []
    for r in T:
        if tk(r) not in tsets: tsets.append(tk(r))
        if r[2] not in tsolv: tsolv.append(r[2])
    td = {(tk(r), r[2]): float(r[3]) for r in T}
    print("TIME, ns per call (min of 7 interleaved reps; multi-rev: both solutions)")
    print(f"{'set':12s}" + "".join(f"{s:>10s}" for s in tsolv))
    for st in tsets:
        print(f"{st:12s}" + "".join(f"{td[(st, s)]:>10.0f}" if (st, s) in td else f"{'-':>10s}" for s in tsolv))
