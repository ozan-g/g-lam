"""An Earth-Mars porkchop plot: thousands of Lambert problems in one call.

For every pair (departure date, arrival date) the Lambert solution gives the hyperbolic excess
velocity at departure (C3 = v_inf^2, the launch energy) and at arrival. g-lam solves the whole
grid in one multi-threaded call.
Run: python 02_porkchop.py            (saves porkchop.png if matplotlib is installed)
"""
import sys
import time

import numpy as np

import geelam
from planets import DAY, MU_SUN, jd, state

quick = "--quick" in sys.argv
dep = jd(2026, 9, 1) + np.arange(0, 240, 4 if quick else 1.0)       # departure dates
tof_days = np.arange(120, 420, 4 if quick else 1.0)                  # flight times
D, T = np.meshgrid(dep, tof_days, indexing="ij")
r1, ve = state("earth", D.ravel())
r2, vm = state("mars", (D + T).ravel())

t0 = time.perf_counter()
v1, v2, status = geelam.solve(r1, r2, T.ravel() * DAY, mu=MU_SUN)     # batch form: arrays of problems
dt = time.perf_counter() - t0
print(f"{status.size} Lambert problems in {dt * 1e3:.1f} ms ({status.size / dt / 1e6:.1f} million per second); "
      f"all solved: {bool((status == geelam.OK).all())}")

c3 = (np.linalg.norm(v1 - ve, axis=1) ** 2).reshape(D.shape)          # km^2/s^2
vinf = np.linalg.norm(v2 - vm, axis=1).reshape(D.shape)               # km/s
i, j = np.unravel_index(np.nanargmin(c3), c3.shape)
print(f"minimum C3 = {c3[i, j]:.2f} km^2/s^2: depart JD {dep[i]:.0f} ({dep[i] - jd(2026, 9, 1):.0f} days after "
      f"2026-09-01), {tof_days[j]:.0f}-day flight, arrival v_inf = {vinf[i, j]:.2f} km/s")
assert 8 < c3[i, j] < 20, "the 2026 Mars window has a minimum C3 of roughly 10-15 km^2/s^2"

try:
    import matplotlib.pyplot as plt
except ImportError:
    sys.exit(0)
fig, ax = plt.subplots(figsize=(7, 5))
cs = ax.contour(dep - dep[0], tof_days, c3.T, levels=[9, 10, 12, 15, 20, 30, 50], cmap="viridis")
ax.clabel(cs, fmt="%g")
ax.plot(dep[i] - dep[0], tof_days[j], "r*", ms=12)
ax.set(xlabel="departure (days after 2026-09-01)", ylabel="time of flight (days)", title="Earth-Mars launch energy C3 (km$^2$/s$^2$)")
fig.savefig("porkchop.png", dpi=120, bbox_inches="tight")
print("saved porkchop.png")
