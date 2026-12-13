"""Multi-revolution transfers: when the time of flight is long enough, the spacecraft can make M
complete revolutions before arriving. For each M >= 1 there are two solutions (short-period and
long-period) or none.
Run: python 03_multirev.py
"""
import numpy as np

import geelam

MU = 398600.4418                      # km^3/s^2
r1 = np.array([7000.0, 0.0, 0.0])     # LEO
r2 = np.array([-5000.0, 6000.0, 500.0])
tof = 6 * 3600.0                       # six hours

m = geelam.max_revolutions(r1, r2, tof, mu=MU)
print(f"with {tof / 3600:.0f} h, up to M = {m} complete revolutions are possible")
for M in range(1, m + 2):
    print(f"  minimum time of flight for M = {M}: {geelam.minimum_tof(r1, r2, M, mu=MU) / 3600:.3f} h")

print("\nevery solution (cost = departure speed relative to a circular orbit at r1):")
v_circ = np.array([0.0, np.sqrt(MU / 7000.0), 0.0])
for s in geelam.solve_all(r1, r2, tof, mu=MU, Mmax=20):
    a = 1 / (2 / np.linalg.norm(r1) - s.v1 @ s.v1 / MU)
    print(f"  M = {s.M}  {str(s.branch):5s}  a = {a:9.1f} km   |dv1| = {np.linalg.norm(s.v1 - v_circ):.3f} km/s")

# A single solution with M revolutions and a chosen branch:
v1, v2 = geelam.solve(r1, r2, tof, mu=MU, M=2, branch="short")
print("\nM = 2, short-period branch: v1 =", v1.round(5))
