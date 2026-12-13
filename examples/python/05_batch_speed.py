"""Throughput: millions of Lambert problems per second from Python (batch API, all cores).
Run: python 05_batch_speed.py
"""
import sys
import time

import numpy as np

import geelam

n = 200_000 if "--quick" in sys.argv else 2_000_000
rng = np.random.default_rng(0)
r1 = np.column_stack([np.ones(n), np.zeros(n), np.zeros(n)])
ang = rng.uniform(0.1, 2 * np.pi - 0.1, n); rad = rng.uniform(0.5, 3, n)
r2 = np.column_stack([rad * np.cos(ang), rad * np.sin(ang), rng.uniform(-0.2, 0.2, n)])
tof = rng.uniform(0.2, 10, n)

for threads in (1, 0):
    t0 = time.perf_counter()
    v1, v2, st = geelam.solve(r1, r2, tof, nthreads=threads)
    dt = time.perf_counter() - t0
    label = "1 thread" if threads == 1 else "all threads"
    print(f"{label:12s}: {n / dt / 1e6:6.2f} million solutions/s ({dt / n * 1e9:.0f} ns each, including Python overhead)")
assert (st == geelam.OK).all()
