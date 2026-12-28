// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Cancellation-free zero-revolution time of flight T(x; lambda) and its first
// three derivatives, in Izzo's non-dimensional variables.
//
// Identity (derived for this project; equivalent to Lancaster's formula):
//     T(x) = eta * K + G
//     y    = sqrt(sigma^2 + lambda^2 x^2)            (sigma^2 = 1 - lambda^2)
//     eta  = y - lambda x                            (>= 0)
//     K    = (1 + lambda^2 x^2) / (1 + x y) + lambda  (>= 0)
//     eta K = (1 + lambda) sigma^2 / (y + x)          x > 0
//           = (1 + lambda) (y - x) / (1 - x^2)       x <= 0   (from y^2 - x^2 = sigma^2 (1 - x^2))
//     u    = (1 - x^2) eta^2,  w = sqrt(|u|)
//     G    = (asin-like(w) - w) / |1-x^2|^(3/2)       (>= 0)
//          = (atan2(w, x y + lambda (1-x^2)) - w) / (1-x^2)^(3/2)   ellipse
//          = (w - asinh(w)) / (x^2-1)^(3/2)                          hyperbola
//          = eta^3 * P(u),  P(u) = sum_k c_k u^(k-1),  c_k = (2k)!/(4^k (k!)^2 (2k+1))   near x = 1
// Every term is a sum of non-negative quantities, each evaluated without
// subtractive cancellation (eta and eta K have rewritten forms where needed), so
// T is accurate to a few ulp over the whole zero-rev domain, including
// lambda -> +-1 (nearly coincident endpoints) and x -> 1 (parabolic).
#pragma once
#include <cmath>

// The cancellation-free formulas need IEEE-754 semantics: -ffast-math (or -Ofast) lets the compiler
// reassociate them back into the cancelling forms and removes the NaN checks.
#if defined(__FAST_MATH__) && !defined(GLAM_ALLOW_FAST_MATH)
#error "g-lam must not be compiled with -ffast-math / -Ofast (define GLAM_ALLOW_FAST_MATH to override at your own risk)"
#endif
#include "jet.hpp"

namespace glam {

// pi without relying on the non-standard kPi macro (absent on MSVC without _USE_MATH_DEFINES)
inline constexpr double kPi = 3.14159265358979323846;

// Templated on the scalar type so the same formulas also run on jets (exact derivatives).
template <class S>
struct LamCtxT {
    S lambda, l2, l3, sig2;  // sig2 = 1 - lambda^2, supplied accurately (= c/s)
    double Mpi = 0.0;        // M * pi for M complete revolutions (ellipse only)
};
using LamCtx = LamCtxT<double>;

namespace detail {

// a b - c d to a few ulp of the result, also when the two products nearly cancel.
// With hardware FMA: Kahan's method (the rounding error of c d is recovered exactly by an fma).
// The idea of using it for r1 x r2 in a Lambert solver came from Fastlambert (Lundeen Cahilly, MIT licence,
// https://github.com/lundeen06/fastlambert); this implementation is our own.
// Without it (e.g. generic x86-64 builds, where std::fma is a slow library call): Dekker's exact
// products a b = p + ep, c d = q + eq; p - q is exact when it cancels (Sterbenz), so
// (p - q) + (ep - eq) is accurate. Define GLAM_NO_HW_FMA to force the portable path.
#if !defined(GLAM_NO_HW_FMA) && (defined(__FMA__) || defined(__aarch64__) || defined(_M_ARM64) || \
                                 (defined(_MSC_VER) && defined(__AVX2__)))
#define GLAM_HW_FMA 1
inline double diff_prod(double a, double b, double c, double d) {
    const double w = c * d;
    return std::fma(a, b, -w) + std::fma(-c, d, w);
}
#else
inline void two_prod(double a, double b, double& p, double& e) {
    constexpr double kSplit = 134217729.0;  // 2^27 + 1 (Veltkamp)
    p = a * b;
    const double ta = kSplit * a, ah = ta - (ta - a), al = a - ah;
    const double tb = kSplit * b, bh = tb - (tb - b), bl = b - bh;
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}
inline double diff_prod(double a, double b, double c, double d) {
    double p, ep, q, eq;
    two_prod(a, b, p, ep);
    two_prod(c, d, q, eq);
    return (p - q) + (ep - eq);
}
#endif

// c_k for k = 1..40 via the exact ratio c_{k+1} = c_k (2k+1)^2 / ((2k+2)(2k+3)), c_1 = 1/6.
constexpr int kNSeries = 40;
struct SeriesCoefs {
    double v[kNSeries];
    constexpr SeriesCoefs() : v{} {
        v[0] = 1.0 / 6;
        for (int k = 1; k < kNSeries; ++k) {
            const double kk = k;
            v[k] = v[k - 1] * (2 * kk + 1) * (2 * kk + 1) / ((2 * kk + 2) * (2 * kk + 3));
        }
    }
};
inline constexpr SeriesCoefs kSeries{};

// Shorter truncations of the same series for small |u| (most near-parabolic evaluations):
// 10 terms give < 1e-17 relative for |u| <= 0.02, 17 terms for |u| <= 0.1 (c_k decrease, so the
// tail is below c_{n+1} |u|^n / (1 - |u|) relative to P >= c_1 - c_2 |u|).
inline double series_P10(double u) {
    const double* c = kSeries.v;
    const double u2 = u * u, u4 = u2 * u2, u8 = u4 * u4;
    const double a = (c[0] + c[1] * u) + u2 * (c[2] + c[3] * u);
    const double b = (c[4] + c[5] * u) + u2 * (c[6] + c[7] * u);
    return a + u4 * b + u8 * (c[8] + c[9] * u);
}
inline double series_P17(double u) {
    const double* c = kSeries.v;
    const double u2 = u * u, u4 = u2 * u2, u8 = u4 * u4, u16 = u8 * u8;
    double p[8];
    for (int i = 0; i < 8; ++i) p[i] = c[2 * i] + c[2 * i + 1] * u;
    const double q0 = p[0] + p[1] * u2, q1 = p[2] + p[3] * u2, q2 = p[4] + p[5] * u2, q3 = p[6] + p[7] * u2;
    return (q0 + q1 * u4) + u8 * (q2 + q3 * u4) + u16 * c[16];
}

// P(u) = sum_{k>=1} c_k u^{k-1}. Truncation after 40 terms: < 1e-17 relative for |u| <= 0.35.
template <class S>
inline S series_P(const S& u) {
    const double* c = kSeries.v;
    // Estrin: pairs -> quads -> ... (depth 6 instead of 39 dependent FMAs)
    S p[20];
    for (int i = 0; i < 20; ++i) p[i] = c[2 * i] + c[2 * i + 1] * u;
    const S u2 = u * u;
    S q[10];
    for (int i = 0; i < 10; ++i) q[i] = p[2 * i] + p[2 * i + 1] * u2;
    const S u4 = u2 * u2;
    S r[5];
    for (int i = 0; i < 5; ++i) r[i] = q[2 * i] + q[2 * i + 1] * u4;
    const S u8 = u4 * u4, u16 = u8 * u8, u32 = u16 * u16;
    return (r[0] + r[1] * u8) + u16 * (r[2] + r[3] * u8) + u32 * r[4];
}

// P(u) = (psi - sin psi) / sin^3 psi for u = sin^2 psi (ellipse), and its continuation (sinh psi - psi) / sinh^3 psi
// for u = -sinh^2 psi (hyperbola), outside the range of the series; cp = cos psi > -1 or cosh psi. Halving the angle,
// with q = cos(psi/2) or cosh(psi/2) and h = 1 / (2 (1 + cp)), so that sin^2(psi/2) = u h:
//     psi - sin psi = 2 (psi/2 - sin(psi/2)) + 2 sin(psi/2) (1 - q),   P(u) = h (2 sqrt(h) P(u h) + 1 / (q (1 + q))).
// All terms are positive, so nothing cancels.
inline double P_half_angle(double u, double cp) {
    if (std::fabs(u) < 0.35 && cp > 0) return series_P(u);
    const double h = 0.5 / (1.0 + cp), q = std::sqrt(0.5 * (1.0 + cp));
    return h * (2.0 * std::sqrt(h) * P_half_angle(u * h, q) + 1.0 / (q * (1.0 + q)));
}

}  // namespace detail

constexpr double kSeriesCut = 0.35;  // |u| below which the series is used

// T(x) given E = x^2 - 1 and y = sqrt(sigma^2 + lambda^2 x^2) (shared with the derivatives).
template <class S>
inline S tof_Ey(const LamCtxT<S>& k, const S& x, const S& E, const S& y) {
    using std::sqrt; using std::asin; using std::acos; using std::log;
    const S lam = k.lambda;
    const S lx = lam * x;
    const S eta = (val(lx) > 0) ? k.sig2 / (y + lx) : y - lx;
    const S xy = x * y;
    // eta K in a form with no subtraction: (1 + lambda) sigma^2 / (y + x) for x > 0, and
    // (1 + lambda)(y - x) / (1 - x^2) for x <= 0, with 1 - x^2 = -E computed as -(x - 1)(x + 1)
    const S etaK = (val(x) > 0) ? (1.0 + lam) * k.sig2 / (y + x) : (1.0 + lam) * (y - x) / (-E);
    const S u = -E * eta * eta;
    const S cpsi = xy - lam * E;  // cos(psi) on the ellipse; psi ~ pi (not small) when negative
    S G;
    if (k.Mpi == 0.0 && std::fabs(val(u)) < kSeriesCut && (val(E) > 0 || val(cpsi) > 0)) {
        G = eta * eta * eta * detail::series_P(u);
    } else if (val(E) < 0) {
        const S sr2 = -E, sr = sqrt(sr2);
        const S w = sr * eta;
        // psi = atan2(w, cpsi), but asin/acos are ~3x cheaper. Each is used where it is well
        // conditioned: asin(w) for psi < ~pi/4 (w is the more accurate input: products of
        // cancellation-free factors), acos(cpsi) around pi/2, pi - asin(w) for psi near pi.
        const S psi = (val(cpsi) >= 0.6) ? asin(w) : (val(cpsi) > -0.7) ? acos(cpsi) : kPi - asin(w);
        G = (psi + k.Mpi - w) / (sr2 * sr);
    } else {
        const S sr = sqrt(E);
        const S w = sr * eta;
        // asinh(w) = log(w + cosh psi). cosh psi = x y - lambda E cancels for lambda > 0 and large x
        // (x y ~ lambda x^2); the identity x y - lambda (x^2 - 1) = x eta + lambda is cancellation-free
        // (eta is computed without cancellation, and x eta >= |lambda| when lambda < 0, x >= 1).
        G = (w - log(w + (x * eta + lam))) / (E * sr);
    }
    return etaK + G;
}

// Hand-written double version (the hot path). The template above is the same formula for jets;
// tests/test_sens.cpp checks that both give identical values. eta_out (optional) receives
// eta = y - lambda x (cancellation-free), which tof_derivs reuses.
inline double tof_Ey(const LamCtx& k, double x, double E, double y, double* eta_out = nullptr) {
    const double lam = k.lambda;
    const double lx = lam * x;
    const double eta = (lx > 0) ? k.sig2 / (y + lx) : y - lx;
    if (eta_out) *eta_out = eta;
    const double xy = x * y;
    const double etaK = (x > 0) ? (1.0 + lam) * k.sig2 / (y + x) : (1.0 + lam) * (y - x) / (-E);
    const double u = -E * eta * eta;
    const double cpsi = xy - lam * E;  // cos(psi) on the ellipse; psi ~ pi (not small) when negative
    double G;
    if (k.Mpi == 0.0 && std::fabs(u) < kSeriesCut && (E > 0 || cpsi > 0)) {
        const double au = std::fabs(u);
        G = eta * eta * eta * (au < 0.02 ? detail::series_P10(u) : au < 0.1 ? detail::series_P17(u) : detail::series_P(u));
    } else if (k.Mpi == 0.0 && cpsi > -0.3 && x * eta + lam < 3.0) {
        G = eta * eta * eta * detail::P_half_angle(u, x * eta + lam);  // psi - w below would lose up to a digit here
    } else if (E < 0) {
        const double sr2 = -E, sr = std::sqrt(sr2);
        const double w = sr * eta;
        // psi = atan2(w, cpsi), but asin/acos are ~3x cheaper. Each is used where it is well
        // conditioned: asin(w) for psi < ~pi/4 (w is the more accurate input: products of
        // cancellation-free factors), acos(cpsi) around pi/2, pi - asin(w) for psi near pi.
        const double psi = (cpsi >= 0.6) ? std::asin(w) : (cpsi > -0.7) ? std::acos(cpsi) : kPi - std::asin(w);
        G = (psi + k.Mpi - w) / (sr2 * sr);
    } else {
        const double sr = std::sqrt(E);
        const double w = sr * eta;
        // asinh(w) = log(w + cosh psi) with cosh psi = x eta + lambda (= x y - lambda E without the
        // cancellation that the latter suffers for lambda > 0 and large x)
        G = (w - std::log(w + (x * eta + lam))) / (E * sr);
    }
    return etaK + G;
}

inline double tof(const LamCtx& k, double x) {
    const double E = (x - 1.0) * (x + 1.0);
    const double lx = k.lambda * x;
    return tof_Ey(k, x, E, std::sqrt(k.sig2 + lx * lx));
}

}  // namespace glam
