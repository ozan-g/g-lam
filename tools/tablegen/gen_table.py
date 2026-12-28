"""Generate include/glam/guess_table.hpp, the starting guess for the zero-revolution solver.

Izzo's non-dimensional form: given lambda in (-1, 1) and T > 0, find x such that T(x; lambda) = T.
The table stores w = 1 + x (so that x -> -1 keeps its precision) as polynomials of degree 5 x 5 in
  u = lambda / (1 + sigma), sigma = sqrt(1 - lambda^2)   (tan(asin(lambda) / 2), smooth at both ends)
  T itself, inside each power of two [2^e, 2^(e+1)).
Row e is read from the exponent bits of T, so a scale range of 2^53 needs no logarithm, cube root or
division. Within a row the cells are found adaptively: bins of sigma^2 (32 for each sign of lambda) are
merged while one polynomial meets the tolerance, and a cell is split into 2, 4 or 8 parts in T where the
surface bends too fast (lambda -> -1 with T = 2 ... 4, where T(x) has a near-kink at x = 0).

The tolerance is LIM = 7.5e-5 times the scale on which T(x) varies, small enough for one quartic step.
Lookup:  m = cell_index[32 (lambda < 0) + floor(32 sigma^2)][e - E0];  cell = (m >> 2) + (3 top mantissa bits of T >> (3 - (m & 3)))
Cell:    centre and 1/half-width of u, the same for T, then the coefficients of s^i t^j at [4 + 6 i + j].

Usage: python gen_table.py <out.hpp>        (about 15 s on 7 cores)
"""
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from numpy.polynomial import chebyshev as C, polynomial as P1

D = 5
NS = 32               # bins of sigma^2 for each sign of lambda
E0, E1 = -12, 40      # powers of two of T
LIM = 7.5e-5
EXTRA = (0, 1, 2)     # rows allowed to split a bin into 4 or 8 parts in T


def tof(lam, s2, x, w):
    """T(x), w = 1 + x given separately. Battin's series near the parabola, closed form elsewhere."""
    y = np.sqrt(s2 + lam * lam * x * x)
    lx = lam * x
    eta = np.where(lx > 0, s2 / (y + np.abs(lx)), y - lx)
    E = (1 - x) * w
    oml = np.where(lam > 0, s2 / (1 + lam), 1 - lam)
    S = 0.5 * (oml - x * eta)
    near = (x > 0) & (np.abs(S) < 0.3)
    Sb = np.where(near, S, 0)
    F = t = np.ones_like(S)
    for k in range(60):
        t = t * (3 + k) / (2.5 + k) * Sb
        F = F + t
    aE = np.maximum(np.abs(E), 1e-300)
    z = np.sqrt(aE)
    psi = np.where(E > 0, np.arctan2(eta * z, x * eta + lam), np.arcsinh(np.minimum(eta * z, 1e300)))
    return np.where(near, 0.5 * (eta**3 * 4 / 3 * F + 4 * lam * eta), (psi / z - x + lam * y) / np.where(E > 0, aE, -aE))


def root(u, T):
    """w = 1 + x at (u, T) by bisection in log w, and the scale of the tolerance there."""
    lam, sig = 2 * u / (1 + u * u), (1 - u * u) / (1 + u * u)
    s2 = sig * sig
    lo, hi = np.full(T.shape, -60.0), np.full(T.shape, 60.0)
    for _ in range(64):
        m = 0.5 * (lo + hi)
        big = tof(lam, s2, np.expm1(m), np.exp(m)) > T
        lo, hi = np.where(big, m, lo), np.where(big, hi, m)
    m = 0.5 * (lo + hi)
    w, x = np.exp(m), np.expm1(m)
    y = np.sqrt(s2 + lam * lam * x * x)
    return w, np.minimum(1, y) ** 0.75 * np.where(x < 0, w, np.maximum(1, x))


CHEB2POLY = np.array([np.pad(C.cheb2poly(np.eye(D + 1)[i]), (0, D + 1))[:D + 1] for i in range(D + 1)])


def urange(i, n):
    """u interval of the sigma^2 bins i ... i + n - 1."""
    a = (i % NS) / NS
    f = [np.sqrt(max(0, 1 - q)) / (1 + np.sqrt(q)) * (1 if i < NS else -1) for q in (a, a + n / NS)]
    return sorted(f)


def fit(u0, u1, t0, t1):
    """Weighted least squares on Chebyshev nodes; returns (max error / tolerance scale, float32 coefficients)."""
    k = np.cos(np.pi * (np.arange(9) + 0.5) / 9)

    def at(P, Q):
        return root(0.5 * (u0 + u1) + 0.5 * (u1 - u0) * P, 0.5 * (t0 + t1) + 0.5 * (t1 - t0) * Q)

    P, Q = np.meshgrid(k, k, indexing="ij")
    w, sc = at(P, Q)
    A = C.chebvander2d(P.ravel(), Q.ravel(), [D, D]) / sc.ravel()[:, None]
    c = np.linalg.lstsq(A, (w / sc).ravel(), rcond=None)[0].reshape(D + 1, D + 1)
    co = np.float32(CHEB2POLY.T @ c @ CHEB2POLY)
    g = np.linspace(-1, 1, 12) * (1 - 1e-9)
    P, Q = np.meshgrid(g, g, indexing="ij")
    w, sc = at(P, Q)
    e = np.abs(P1.polyval2d(P, Q, co.astype(float)) - w) / sc
    return (np.where(np.isfinite(e), e, 1e9).max() if np.isfinite(co).all() else 1e9), co


def row(e):
    """Cells [(first bin, bins, shift, [(error, coefficients)])] of one power of two, fewest cells first."""
    warnings.filterwarnings("ignore")

    def best(i, n):
        here = None
        for s in range(0, 4 if n == 1 and e in EXTRA else 2):
            r = [fit(*urange(i, n), 2.0**e * (1 + j / 2**s), 2.0**e * (1 + (j + 1) / 2**s)) for j in range(2**s)]
            err = max(q[0] for q in r)
            if err < LIM or n == 1:
                here = (2**s, [(i, n, s, r)])
            if err < LIM or (n > 1 and err > LIM * 60 * 30 ** (1 - s)):
                break
        if n == 1 or (here and here[0] == 1):
            return here
        a, b = best(i, n // 2), best(i + n // 2, n // 2)
        return here if here and here[0] <= a[0] + b[0] else (a[0] + b[0], a[1] + b[1])

    return best(0, NS)[1] + best(NS, NS)[1]


def num(v):
    s = f"{float(np.float32(v)):.9g}"
    return (s if "." in s or "e" in s else s + ".") + "f"


def main(out):
    with ProcessPoolExecutor(7) as ex:
        rows = list(ex.map(row, range(E0, E1 + 1)))
    cells, index, over = [], np.zeros((2 * NS, E1 - E0 + 1), dtype=int), 0
    for k, r in enumerate(rows):
        for i, n, s, parts in r:
            index[i:i + n, k] = 4 * len(cells) + s
            u0, u1 = urange(i, n)
            for j, (err, co) in enumerate(parts):
                t0, t1 = 2.0 ** (E0 + k) * (1 + j / 2**s), 2.0 ** (E0 + k) * (1 + (j + 1) / 2**s)
                cells.append([(u0 + u1) / 2, 2 / (u1 - u0), (t0 + t1) / 2, 2 / (t1 - t0), *co.ravel()])
                over += err > LIM
    assert index.max() < 65536
    print(f"{len(cells)} cells, {(len(cells) * 160 + index.size * 2) / 1024:.1f} KB; {over} cells above the tolerance (they cost a second step)")
    L = ["// Generated by tools/tablegen/gen_table.py. Do not edit.", "#pragma once", "", "#include <cstdint>", "", "namespace glam_table {",
         f"inline constexpr int E0 = {E0}, E1 = {E1};  // powers of two of T",
         "// 4 * first cell + log2(parts in T), by sign of lambda and sigma^2, and by exponent of T",
         f"inline constexpr std::uint16_t cell_index[{2 * NS}][{E1 - E0 + 1}] = {{"]
    L += ["    {" + ", ".join(map(str, r)) + "}," for r in index]
    L += ["};", "// centre and 1/half-width of u and of T, then w = 1 + x as coefficients of s^i t^j",
          f"alignas(64) inline constexpr float cell[{len(cells)}][40] = {{"]
    L += ["    {" + ", ".join(map(num, c)) + "}," for c in cells]
    L += ["};", "}  // namespace glam_table", ""]
    open(out, "w").write("\n".join(L))


if __name__ == "__main__":
    main(sys.argv[1])
