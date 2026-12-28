// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// M >= 1 next to the minimum time of flight. There the two solutions merge into a double root:
// T(x) - T ~ T'' (x - x_M)^2 / 2, so a rounding error of T moves x by its square root and plain double
// precision is left with about 8 digits, or with the wrong answer on whether a solution exists.
// Geometry and T(x) are therefore evaluated here in double-double arithmetic (~32 digits; Dekker 1971,
// Knuth), at a few double-precision abscissas; derivatives stay in double. Used only within 1e-6
// (relative) of the minimum.
#pragma once
#include <cmath>

#include "tof.hpp"

namespace glam {
namespace dd {

struct DD { double h, l; };

inline DD quick_sum(double a, double b) { const double s = a + b; return {s, b - (s - a)}; }  // |a| >= |b|
inline DD two_sum(double a, double b) { const double s = a + b, t = s - a; return {s, (a - (s - t)) + (b - t)}; }
inline DD two_mul(double a, double b) {
#ifdef GLAM_HW_FMA
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
#else
    DD r;
    detail::two_prod(a, b, r.h, r.l);
    return r;
#endif
}
inline DD operator-(DD a) { return {-a.h, -a.l}; }
inline DD operator+(DD a, DD b) {
    DD s = two_sum(a.h, b.h);
    const DD t = two_sum(a.l, b.l);
    s = quick_sum(s.h, s.l + t.h);
    return quick_sum(s.h, s.l + t.l);
}
inline DD operator-(DD a, DD b) { return a + (-b); }
inline DD operator*(DD a, DD b) {
    const DD p = two_mul(a.h, b.h);
    return quick_sum(p.h, p.l + (a.h * b.l + a.l * b.h));
}
inline DD operator/(DD a, DD b) {
    const double q1 = a.h / b.h;
    DD r = a - b * DD{q1, 0};
    const double q2 = r.h / b.h;
    r = r - b * DD{q2, 0};
    return quick_sum(q1, q2) + DD{r.h / b.h, 0};
}
inline DD sqrt(DD a) {
    if (!(a.h > 0)) return {0, 0};
    const double x = std::sqrt(a.h);
    const DD r = a - two_mul(x, x);
    return quick_sum(x, r.h / (2 * x));
}
inline DD num(double a) { return {a, 0}; }
inline DD half(DD a) { return {0.5 * a.h, 0.5 * a.l}; }

constexpr DD kPi2{3.141592653589793116e+00, 1.224646799147353207e-16};

// sin and cos of a double in [0, pi]: Taylor series at a/16, then four double-angle steps
inline void sincos(double a, DD& s, DD& c) {
    const DD t = num(a / 16), t2 = t * t;
    DD ts = t, tc = half(t2);
    s = t;
    DD v = tc;  // 1 - cos, kept separately so that the doublings do not cancel
    for (int k = 1; k <= 11; ++k) {
        ts = -(ts * t2 / num((2.0 * k) * (2 * k + 1)));
        tc = -(tc * t2 / num((2.0 * k + 1) * (2 * k + 2)));
        s = s + ts;
        v = v + tc;
    }
    for (int i = 0; i < 4; ++i) {
        const DD cs = num(1) - v;
        const DD s1 = s * cs, v1 = s * s;  // sin 2a = 2 sin a cos a, 1 - cos 2a = 2 sin^2 a
        s = {2 * s1.h, 2 * s1.l};
        v = {2 * v1.h, 2 * v1.l};
    }
    c = num(1) - v;
}

struct Problem {
    DD lam, sig2, opl, T, Mpi;

    // same geometry as make_geom; sgn = +-1 is the sign of lambda
    Problem(const double r1[3], const double r2[3], double tof, double mu, double sgn, int M) {
        DD a1{0, 0}, a2{0, 0}, c2{0, 0}, dot{0, 0}, h2{0, 0};
        for (int i = 0; i < 3; ++i) {
            const int j = (i + 1) % 3, k = (i + 2) % 3;
            const DD d = two_sum(r2[i], -r1[i]), h = two_mul(r1[j], r2[k]) - two_mul(r1[k], r2[j]);
            a1 = a1 + two_mul(r1[i], r1[i]);
            a2 = a2 + two_mul(r2[i], r2[i]);
            c2 = c2 + d * d;
            dot = dot + two_mul(r1[i], r2[i]);
            h2 = h2 + h * h;
        }
        const DD R1 = sqrt(a1), R2 = sqrt(a2), c = sqrt(c2), s = half(R1 + R2 + c), rr = R1 * R2;
        const DD P = dot.h >= 0 ? rr + dot : h2 / (rr - dot);
        const DD al = sqrt(half(P)) / s;
        lam = sgn < 0 ? -al : al;
        sig2 = c / s;
        opl = lam.h > 0 ? num(1) + al : sig2 / (num(1) + al);
        T = num(tof) * sqrt(num(2 * mu) / s) / s;
        Mpi = num(M) * kPi2;
    }

    // T(x) on the M-revolution curve, -1 < x < 1 (the formula of tof.hpp)
    DD tof(double x) const {
        const DD E = two_sum(1, -x) * two_sum(1, x), X = num(x), lx = lam * X, y = sqrt(sig2 + lx * lx);
        const DD eta = lx.h > 0 ? sig2 / (y + lx) : y - lx;
        const DD eK = opl * (x > 0 ? sig2 / (y + X) : (y - X) / E);
        const DD cps = X * eta + lam, sE = sqrt(E), w = sE * eta;
        // psi with sin psi = w, cos psi = cps: a double approximation plus sin(psi - psi0)
        const double p0 = std::atan2(w.h, cps.h);
        DD s0, c0;
        sincos(p0, s0, c0);
        const DD psi = num(p0) + (w * c0 - cps * s0);
        return eK + (Mpi + (psi - w)) / (E * sE);
    }
};

}  // namespace dd
}  // namespace glam
