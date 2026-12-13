"""Planet positions from JPL's "Approximate Positions of the Planets" (E. M. Standish, Table 1:
Keplerian elements and rates, valid 1800-2050). Accuracy is a few thousand km for the inner planets,
enough for mission-design examples. Heliocentric ecliptic J2000 frame, km and km/s."""
import numpy as np

AU = 1.495978707e8          # km
MU_SUN = 1.32712440018e11   # km^3/s^2
DAY = 86400.0

# a [au], e, I [deg], L [deg], long. perihelion [deg], long. ascending node [deg]; then rates per century
ELEMENTS = {
    "venus": ([0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255],
              [0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418]),
    "earth": ([1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0],
              [0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0]),
    "mars": ([1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891],
             [0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343]),
    "jupiter": ([5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909],
                [-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106]),
}


def jd(year, month, day):
    """Julian date at 0h UT of a Gregorian calendar date."""
    a = (14 - month) // 12
    y, m = year + 4800 - a, month + 12 * a - 3
    return day + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400 - 32045 - 0.5


def state(planet, t_jd):
    """Position (km) and velocity (km/s) of a planet at Julian date(s) t_jd (scalar or array)."""
    el, rate = ELEMENTS[planet]
    T = (np.asarray(t_jd, dtype=float) - 2451545.0) / 36525.0
    a, e, I, L, wbar, node = (np.asarray(x0) + dx * T for x0, dx in zip(el, rate))
    a = a * AU
    I, L, wbar, node = np.radians(I), np.radians(L), np.radians(wbar), np.radians(node)
    w, M = wbar - node, np.remainder(L - wbar + np.pi, 2 * np.pi) - np.pi
    E = M.copy() if np.ndim(M) else float(M)
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    n = np.sqrt(MU_SUN / a ** 3)
    x, y = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E)
    Ed = n / (1 - e * np.cos(E))
    vx, vy = -a * np.sin(E) * Ed, a * np.sqrt(1 - e * e) * np.cos(E) * Ed
    cw, sw, cO, sO, ci, si = np.cos(w), np.sin(w), np.cos(node), np.sin(node), np.cos(I), np.sin(I)
    R = np.array([[cw * cO - sw * sO * ci, -sw * cO - cw * sO * ci],
                  [cw * sO + sw * cO * ci, -sw * sO + cw * cO * ci],
                  [sw * si, cw * si]])
    r = np.einsum("ij...,j...->...i", R, np.array([x, y]))
    v = np.einsum("ij...,j...->...i", R, np.array([vx, vy]))
    return r, v
