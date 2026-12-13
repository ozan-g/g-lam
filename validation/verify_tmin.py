"""Numerical check of the multi-revolution time bounds (docs/tmin_bound.md), 50 digits.

For lambda on a grid in (-1, 1) and several M, computes T_min(M) = min_x T(x; M) by
golden-section + Newton on T'(x) = 0, using Lagrange's equation written with atan2
(not g-lam's T = eta K + G), and checks
  (a) M pi <= T_min(M) <= M pi + T00(lambda)       (Theorem 1 and Corollary 2)
  (b) T_min(M+1) - T_min(M) >= pi                    (Corollary 3)
  (c) floor(T/pi) - 1 <= Mmax(T) <= floor(T/pi)      (Corollary 4), on random T.
"""
import random
import mpmath as mp

mp.mp.dps = 50


def T_of_x(x, lam, M):
    s2 = 1 - lam * lam
    E = (x - 1) * (x + 1)
    y = mp.sqrt(s2 + lam * lam * x * x)
    sr = mp.sqrt(-E)
    psi = mp.atan2(sr * (y - lam * x), x * y - lam * E)
    return ((psi + M * mp.pi) / sr - x + lam * y) / (-E)


def tmin(lam, M):
    f = lambda x: T_of_x(x, lam, M)
    a, b = mp.mpf(-1) + mp.mpf(10) ** -20, mp.mpf(1) - mp.mpf(10) ** -20
    g = (mp.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    for _ in range(120):
        if f(c) < f(d):
            b, d = d, c
            c = b - g * (b - a)
        else:
            a, c = c, d
            d = a + g * (b - a)
    x = (a + b) / 2
    x = mp.findroot(lambda z: mp.diff(f, z), x)
    return f(x)


def main():
    worst_lo = worst_hi = worst_gap = mp.inf
    lams = [mp.mpf(v) for v in ("-0.999999", "-0.99", "-0.9", "-0.7", "-0.4", "-0.1", "0", "0.1",
                                 "0.4", "0.7", "0.9", "0.99", "0.999999")]
    Ms = [1, 2, 3, 5, 10, 30, 100, 1000]
    for lam in lams:
        T00 = mp.acos(lam) + lam * mp.sqrt(1 - lam * lam)
        prev = None
        for M in Ms:
            t = tmin(lam, M)
            lo, hi = t - M * mp.pi, (M * mp.pi + T00) - t
            worst_lo, worst_hi = min(worst_lo, lo), min(worst_hi, hi)
            assert lo > 0 and hi >= 0, (lam, M, lo, hi)
            if prev is not None and prev[0] == M - 1:
                gap = t - prev[1] - mp.pi
                worst_gap = min(worst_gap, gap)
                assert gap >= 0, (lam, M, gap)
            prev = (M, t)
        # consecutive M for the monotonicity check
        for M in (1, 2, 3, 4):
            gap = tmin(lam, M + 1) - tmin(lam, M) - mp.pi
            worst_gap = min(worst_gap, gap)
            assert gap >= 0, (lam, M, gap)
    print(f"(a) min [T_min - M pi]          = {mp.nstr(worst_lo, 5)}  (> 0)")
    print(f"(a) min [M pi + T00 - T_min]    = {mp.nstr(worst_hi, 5)}  (>= 0)")
    print(f"(b) min [T_min(M+1)-T_min(M)-pi] = {mp.nstr(worst_gap, 5)}  (>= 0)")
    # (c) Mmax vs floor(T/pi)
    random.seed(5)
    bad = 0
    for _ in range(300):
        lam = mp.mpf(random.uniform(-0.999, 0.999))
        T = mp.mpf(10) ** random.uniform(0.6, 2.3)
        K = int(mp.floor(T / mp.pi))
        Mmax = 0
        for M in range(max(K - 1, 1), K + 2):
            if tmin(lam, M) <= T:
                Mmax = M
        if K >= 1 and tmin(lam, max(K - 1, 1)) > T and K - 1 >= 1:
            bad += 1
        if not (K - 1 <= Mmax <= K):
            bad += 1
    print(f"(c) cases violating floor(T/pi)-1 <= Mmax <= floor(T/pi): {bad} / 300")


if __name__ == "__main__":
    main()
