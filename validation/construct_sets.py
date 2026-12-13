"""Large-scale validation sets constructed from known orbits (see python/geelam/validate.py).

Writes, per family, benchmark-format files that every solver in the harness can be graded on:
  data/val/<set>.bin       int64 n, then n records r1(3) r2(3) tof theta [M]   (mu = 1, prograde)
  data/val/<set>.ref.bin   int64 n, then zero-rev: v1 v2 0 | multi-rev: 1 v1s v2s v1l v2l 0
                           (s = short-period / smaller a, l = long-period), 50-digit references
  data/val/<set>.cond.bin  int64 n, then kappa per case (largest change under a 1-ulp input change)
  data/val/<set>.meta.npy  e, dnu, M per case
Families with both zero- and multi-revolution problems are split into <family>_zero and _mrev.

Usage: python validation/construct_sets.py <family> <n> [seed] [workers]
Reproducible: case i of family f with seed s depends only on (s, i).
"""
import os
import struct
import sys
import time

import numpy as np

import geelam.validate as V

G = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(G, "data", "val")


def write(name, cases):
    if not cases:
        return
    mrev = cases[0]["M"] > 0
    n = len(cases)
    with open(f"{OUT}/{name}.bin", "wb") as f:
        f.write(struct.pack("<q", n))
        rec = np.array([c["r1"] + c["r2"] + [c["tof"], c["theta"]] + ([float(c["M"])] if mrev else []) for c in cases])
        f.write(rec.astype("<f8").tobytes())
    with open(f"{OUT}/{name}.ref.bin", "wb") as f:
        f.write(struct.pack("<q", n))
        if mrev:
            ref = np.array([[1.0] + c["ref"][0] + c["ref"][1] + [0.0] for c in cases])
        else:
            ref = np.array([c["ref"][0] + [0.0] for c in cases])
        f.write(ref.astype("<f8").tobytes())
    with open(f"{OUT}/{name}.cond.bin", "wb") as f:
        f.write(struct.pack("<q", n))
        f.write(np.array([c["kappa"] for c in cases]).astype("<f8").tobytes())
    np.save(f"{OUT}/{name}.meta.npy", np.array([[c["e"], c["dnu"], c["M"]] for c in cases]))
    print(f"  {name}: {n} cases", flush=True)


def main():
    fam, n = sys.argv[1], int(sys.argv[2])
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else None
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    cases, skipped = V.generate(fam, n, seed, workers, chunksize=256)
    print(f"{fam}: {len(cases)} constructed, {skipped} draws skipped, {time.time() - t0:.0f} s", flush=True)
    zero = [c for c in cases if c["M"] == 0]
    mrev = [c for c in cases if c["M"] > 0]
    if zero and mrev:
        write(f"{fam}_zero", zero); write(f"{fam}_mrev", mrev)
    else:
        write(fam, cases)
    with open(f"{OUT}/{fam}.log", "w") as f:
        f.write(f"family={fam} n={len(cases)} seed={seed} skipped_draws={skipped} seconds={time.time() - t0:.0f}\n")


if __name__ == "__main__":
    main()
