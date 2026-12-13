"""Exact derivatives of the Lambert solution, and why they matter for optimisation.

geelam.sensitivities returns J = d(v1, v2)/d(r1, r2, tof) (6x7) and the second derivatives H (6x7x7),
exactly (no finite differences). Here they give the gradient of the launch energy C3 with respect
to the departure and arrival dates by the chain rule, and a Newton iteration finds the C3-optimal
Earth-Mars transfer in a few steps.
Run: python 04_sensitivities.py
"""
import numpy as np

import geelam
from planets import DAY, MU_SUN, jd, state


def ddt(f, t, h=2.0 ** -10):
    """Time derivative (per second) of an ephemeris quantity by central differences (cheap and
    accurate: the ephemeris is smooth). Only the Lambert part uses g-lam's exact derivatives."""
    return (f(t + h) - f(t - h)) / (2 * h * DAY)


def c3_and_gradient(t_dep, t_arr):
    """C3 (km^2/s^2) and its gradient with respect to (t_dep, t_arr) in days."""
    (r1, ve), (r2, _) = state("earth", t_dep), state("mars", t_arr)
    re_dot = ddt(lambda t: state("earth", t)[0], t_dep)      # d r_earth / dt
    rm_dot = ddt(lambda t: state("mars", t)[0], t_arr)       # d r_mars / dt
    ve_dot = ddt(lambda t: state("earth", t)[1], t_dep)      # d v_earth / dt
    v1, v2, J = geelam.sensitivities(r1, r2, (t_arr - t_dep) * DAY, mu=MU_SUN, order=1)
    dv = v1 - ve
    # chain rule: dv1/dt_dep = J_r1 . r_earth' - J_tof ;  dv1/dt_arr = J_r2 . r_mars' + J_tof   (per second)
    dv1_ddep = J[:3, 0:3] @ re_dot - J[:3, 6]
    dv1_darr = J[:3, 3:6] @ rm_dot + J[:3, 6]
    g = 2 * np.array([dv @ (dv1_ddep - ve_dot), dv @ dv1_darr]) * DAY
    return dv @ dv, g


t = np.array([jd(2026, 10, 1), jd(2026, 10, 1) + 300])     # initial guess: depart Oct 1, 300-day flight
c3, g = c3_and_gradient(*t)
h = 2.0 ** -8  # power of two: exactly representable offset from a Julian date (no rounding of h)
fd = np.array([(c3_and_gradient(t[0] + h, t[1])[0] - c3_and_gradient(t[0] - h, t[1])[0]) / (2 * h),
               (c3_and_gradient(t[0], t[1] + h)[0] - c3_and_gradient(t[0], t[1] - h)[0]) / (2 * h)])
print(f"gradient from exact sensitivities: {g}")
print(f"gradient by finite differences:    {fd}  (relative difference {np.linalg.norm(g - fd) / np.linalg.norm(g):.1e})")
assert np.linalg.norm(g - fd) < 1e-6 * np.linalg.norm(g)

# Gauss-Newton style descent with a numerical Hessian of the 2-variable function (built from the
# exact gradients); converges in a handful of steps
for it in range(12):
    c3, g = c3_and_gradient(*t)
    Hn = np.column_stack([(c3_and_gradient(*(t + d))[1] - c3_and_gradient(*(t - d))[1]) / 2e-2
                          for d in (np.array([1e-2, 0]), np.array([0, 1e-2]))])
    step = -np.linalg.solve(Hn, g)
    if not np.all(np.linalg.eigvalsh(0.5 * (Hn + Hn.T)) > 0):
        step = -g / np.linalg.norm(g) * 5.0
    t = t + np.clip(step, -30, 30)
    print(f"  iteration {it}: C3 = {c3:.6f} km^2/s^2, |gradient| = {np.linalg.norm(g):.2e}")
    if np.linalg.norm(g) < 1e-8:
        break
print(f"optimum: depart JD {t[0]:.3f}, flight {t[1] - t[0]:.2f} days, C3 = {c3:.4f} km^2/s^2")
assert np.linalg.norm(g) < 1e-6
