"""Your first Lambert problem with g-lam.

Lambert's problem: find the orbit that takes a spacecraft from position r1 to position r2 in a
given time. g-lam returns the velocity needed at r1 (departure) and the velocity at r2 (arrival).
Run: python 01_first_transfer.py
"""
import numpy as np

import geelam

MU_EARTH = 398600.4418  # km^3/s^2

# Curtis, "Orbital Mechanics for Engineering Students", Example 5.2 (positions in km, time in s)
r1 = np.array([5000.0, 10000.0, 2100.0])
r2 = np.array([-14600.0, 2500.0, 7000.0])
tof = 3600.0  # one hour

v1, v2 = geelam.solve(r1, r2, tof, mu=MU_EARTH)
print("departure velocity v1 =", v1.round(4), "km/s")   # textbook: [-5.9925  1.9254  3.2456]
print("arrival velocity   v2 =", v2.round(4), "km/s")   # textbook: [-3.3125 -4.1966 -0.3853]

# The orbit you just found: semi-major axis and eccentricity from (r1, v1)
h = np.cross(r1, v1)
e_vec = np.cross(v1, h) / MU_EARTH - r1 / np.linalg.norm(r1)
a = 1 / (2 / np.linalg.norm(r1) - v1 @ v1 / MU_EARTH)
print(f"transfer orbit: a = {a:.1f} km, e = {np.linalg.norm(e_vec):.4f}")

# Direction of motion. By default the motion is counter-clockwise seen from +z (prograde);
# the retrograde solution goes the other way around (transfer angle 360 deg minus the angle).
v1r, v2r = geelam.solve(r1, r2, tof, mu=MU_EARTH, retrograde=True)
print("retrograde departure velocity:", v1r.round(4), "km/s")

# Errors are Python exceptions with clear messages
try:
    geelam.solve(r1, r2, -10.0, mu=MU_EARTH)
except geelam.InvalidInputError as err:
    print("caught:", err)
try:
    geelam.solve(r1, r2, tof, mu=MU_EARTH, M=3)   # three full revolutions in one hour: impossible
except geelam.NoSolutionError as err:
    print("caught:", err)
