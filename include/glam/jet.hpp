// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Second-order forward-mode "jets": value, gradient and (full symmetric) Hessian with
// respect to N independent variables. Used for g-lam's exact sensitivities.
#pragma once
#include <cmath>

namespace glam {

template <int N>
struct J2 {
    double v = 0, g[N] = {}, H[N][N] = {};
    J2() = default;
    J2(double c) : v(c) {}  // constant (implicit, so formulas written for double compile unchanged)
    static J2 var(double value, int i) { J2 r(value); r.g[i] = 1.0; return r; }
};

inline double val(double a) { return a; }
template <int N> inline double val(const J2<N>& a) { return a.v; }

// unary rule: f(a) with f0 = f(a.v), f1 = f'(a.v), f2 = f''(a.v)
template <int N>
inline J2<N> unary(const J2<N>& a, double f0, double f1, double f2) {
    J2<N> r(f0);
    for (int i = 0; i < N; ++i) r.g[i] = f1 * a.g[i];
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) r.H[i][j] = f1 * a.H[i][j] + f2 * a.g[i] * a.g[j];
    return r;
}

template <int N> inline J2<N> operator-(const J2<N>& a) { return unary(a, -a.v, -1.0, 0.0); }
template <int N> inline J2<N> operator+(const J2<N>& a, const J2<N>& b) {
    J2<N> r(a.v + b.v);
    for (int i = 0; i < N; ++i) r.g[i] = a.g[i] + b.g[i];
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) r.H[i][j] = a.H[i][j] + b.H[i][j];
    return r;
}
template <int N> inline J2<N> operator-(const J2<N>& a, const J2<N>& b) {
    J2<N> r(a.v - b.v);
    for (int i = 0; i < N; ++i) r.g[i] = a.g[i] - b.g[i];
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) r.H[i][j] = a.H[i][j] - b.H[i][j];
    return r;
}
template <int N> inline J2<N> operator*(const J2<N>& a, const J2<N>& b) {
    J2<N> r(a.v * b.v);
    for (int i = 0; i < N; ++i) r.g[i] = a.v * b.g[i] + b.v * a.g[i];
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) r.H[i][j] = a.v * b.H[i][j] + b.v * a.H[i][j] + a.g[i] * b.g[j] + b.g[i] * a.g[j];
    return r;
}
template <int N> inline J2<N> inv(const J2<N>& b) { const double i = 1.0 / b.v; return unary(b, i, -i * i, 2.0 * i * i * i); }
template <int N> inline J2<N> operator/(const J2<N>& a, const J2<N>& b) { return a * inv(b); }

// mixed with double
template <int N> inline J2<N> operator+(const J2<N>& a, double c) { J2<N> r = a; r.v += c; return r; }
template <int N> inline J2<N> operator+(double c, const J2<N>& a) { return a + c; }
template <int N> inline J2<N> operator-(const J2<N>& a, double c) { J2<N> r = a; r.v -= c; return r; }
template <int N> inline J2<N> operator-(double c, const J2<N>& a) { return unary(a, c - a.v, -1.0, 0.0); }
template <int N> inline J2<N> operator*(const J2<N>& a, double c) {
    J2<N> r(a.v * c);
    for (int i = 0; i < N; ++i) r.g[i] = a.g[i] * c;
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) r.H[i][j] = a.H[i][j] * c;
    return r;
}
template <int N> inline J2<N> operator*(double c, const J2<N>& a) { return a * c; }
template <int N> inline J2<N> operator/(const J2<N>& a, double c) { return a * (1.0 / c); }
template <int N> inline J2<N> operator/(double c, const J2<N>& b) { return inv(b) * c; }

template <int N> inline J2<N> sqrt(const J2<N>& a) {
    const double s = std::sqrt(a.v);
    return unary(a, s, 0.5 / s, -0.25 / (s * a.v));
}
template <int N> inline J2<N> log(const J2<N>& a) { return unary(a, std::log(a.v), 1.0 / a.v, -1.0 / (a.v * a.v)); }
template <int N> inline J2<N> asin(const J2<N>& a) {
    const double q = 1.0 - a.v * a.v, rq = 1.0 / std::sqrt(q);
    return unary(a, std::asin(a.v), rq, a.v * rq / q);
}
template <int N> inline J2<N> acos(const J2<N>& a) {
    const double q = 1.0 - a.v * a.v, rq = 1.0 / std::sqrt(q);
    return unary(a, std::acos(a.v), -rq, -a.v * rq / q);
}
template <int N> inline J2<N> fabs(const J2<N>& a) { return a.v < 0 ? -a : a; }


// First-order jets (value + gradient), same interface without the Hessian.
template <int N>
struct J1 {
    double v = 0, g[N] = {};
    J1() = default;
    J1(double c) : v(c) {}
    static J1 var(double value, int i) { J1 r(value); r.g[i] = 1.0; return r; }
};
template <int N> inline double val(const J1<N>& a) { return a.v; }
template <int N> inline J1<N> unary(const J1<N>& a, double f0, double f1, double) {
    J1<N> r(f0); for (int i = 0; i < N; ++i) r.g[i] = f1 * a.g[i]; return r;
}
template <int N> inline J1<N> operator-(const J1<N>& a) { return unary(a, -a.v, -1.0, 0.0); }
template <int N> inline J1<N> operator+(const J1<N>& a, const J1<N>& b) { J1<N> r(a.v + b.v); for (int i = 0; i < N; ++i) r.g[i] = a.g[i] + b.g[i]; return r; }
template <int N> inline J1<N> operator-(const J1<N>& a, const J1<N>& b) { J1<N> r(a.v - b.v); for (int i = 0; i < N; ++i) r.g[i] = a.g[i] - b.g[i]; return r; }
template <int N> inline J1<N> operator*(const J1<N>& a, const J1<N>& b) { J1<N> r(a.v * b.v); for (int i = 0; i < N; ++i) r.g[i] = a.v * b.g[i] + b.v * a.g[i]; return r; }
template <int N> inline J1<N> inv(const J1<N>& b) { const double i = 1.0 / b.v; return unary(b, i, -i * i, 0.0); }
template <int N> inline J1<N> operator/(const J1<N>& a, const J1<N>& b) { return a * inv(b); }
template <int N> inline J1<N> operator+(const J1<N>& a, double c) { J1<N> r = a; r.v += c; return r; }
template <int N> inline J1<N> operator+(double c, const J1<N>& a) { return a + c; }
template <int N> inline J1<N> operator-(const J1<N>& a, double c) { J1<N> r = a; r.v -= c; return r; }
template <int N> inline J1<N> operator-(double c, const J1<N>& a) { return unary(a, c - a.v, -1.0, 0.0); }
template <int N> inline J1<N> operator*(const J1<N>& a, double c) { J1<N> r(a.v * c); for (int i = 0; i < N; ++i) r.g[i] = a.g[i] * c; return r; }
template <int N> inline J1<N> operator*(double c, const J1<N>& a) { return a * c; }
template <int N> inline J1<N> operator/(const J1<N>& a, double c) { return a * (1.0 / c); }
template <int N> inline J1<N> operator/(double c, const J1<N>& b) { return inv(b) * c; }
template <int N> inline J1<N> sqrt(const J1<N>& a) { const double s = std::sqrt(a.v); return unary(a, s, 0.5 / s, 0.0); }
template <int N> inline J1<N> log(const J1<N>& a) { return unary(a, std::log(a.v), 1.0 / a.v, 0.0); }
template <int N> inline J1<N> asin(const J1<N>& a) { return unary(a, std::asin(a.v), 1.0 / std::sqrt(1.0 - a.v * a.v), 0.0); }
template <int N> inline J1<N> acos(const J1<N>& a) { return unary(a, std::acos(a.v), -1.0 / std::sqrt(1.0 - a.v * a.v), 0.0); }

}  // namespace glam
