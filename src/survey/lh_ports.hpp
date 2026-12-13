// SPDX-License-Identifier: GPL-3.0-only AND BSD-3-Clause
// Licence: LICENSES/GPL-3.0.txt, as the lamberthub original's. The brentq routine is a transcription of
// SciPy's brentq.c, Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers, BSD-3-Clause
// (LICENSES/BSD-3-Clause_SciPy.txt). Benchmark harness only; not part of the g-lam library.
// Line-by-line C++ ports of two lamberthub solvers (J. Martinez Garrido et al., GPL-3.0,
// https://github.com/jorgepiloto/lamberthub, commit 5010709): thorne2004 (series_solvers/thorne.py,
// which solves Lagrange's equation for a with scipy's brentq) and der2011
// (universal_solvers/der.py, Laguerre on Sun's equation with brentq fallbacks).
// Benchmark-only (survey 2026-11-27); a GPL derivative, never linked into g-lam.
// brentq is a transcription of scipy/optimize/Zeros/brentq.c. Errors raised by the Python code
// (ValueError, non-convergence) return 0. Tolerances are arguments (survey: atol = rtol = 1e-14).
#pragma once
#include <algorithm>
#include <cmath>

namespace lh {
constexpr double EPS = 2.220446049250313e-16;
struct Tol { double atol = 1e-14, rtol = 1e-14; int maxiter = 200; };
inline double nrm(const double a[3]) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
inline void cross(const double a[3], const double b[3], double c[3]) {
    c[0] = a[1] * b[2] - a[2] * b[1]; c[1] = a[2] * b[0] - a[0] * b[2]; c[2] = a[0] * b[1] - a[1] * b[0];
}
inline bool isclose(double a, double b, double atol, double rtol) { return std::fabs(a - b) <= atol + rtol * std::fabs(b); }
// utils/angles.get_transfer_angle (prograde)
inline double transfer_angle(const double r1[3], const double r2[3]) {
    double h[3]; cross(r1, r2, h);
    if (h[0] == 0 && h[1] == 0 && h[2] == 0) return 0;  // (collinear branch; not reached by the survey sets)
    const double d = (r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2]) / (nrm(r1) * nrm(r2));
    const double a = std::acos(std::max(-1.0, std::min(1.0, d)));
    return h[2] >= 0 ? a : 2 * M_PI - a;
}

// scipy brentq; ok = false on sign error or non-convergence
template <class F>
inline double brentq(F f, double xa, double xb, double xtol, double rtol, int iter, bool& ok) {
    double xpre = xa, xcur = xb, xblk = 0, fblk = 0, spre = 0, scur = 0;
    double fpre = f(xpre), fcur = f(xcur);
    ok = true;
    if (fpre == 0) return xpre;
    if (fcur == 0) return xcur;
    if (std::signbit(fpre) == std::signbit(fcur)) { ok = false; return NAN; }
    for (int i = 0; i < iter; ++i) {
        if (fpre != 0 && fcur != 0 && std::signbit(fpre) != std::signbit(fcur)) { xblk = xpre; fblk = fpre; spre = scur = xcur - xpre; }
        if (std::fabs(fblk) < std::fabs(fcur)) { xpre = xcur; xcur = xblk; xblk = xpre; fpre = fcur; fcur = fblk; fblk = fpre; }
        const double delta = (xtol + rtol * std::fabs(xcur)) / 2, sbis = (xblk - xcur) / 2;
        if (fcur == 0 || std::fabs(sbis) < delta) return xcur;
        if (std::fabs(spre) > delta && std::fabs(fcur) < std::fabs(fpre)) {
            double stry;
            if (xpre == xblk) stry = -fcur * (xcur - xpre) / (fcur - fpre);
            else {
                const double dpre = (fpre - fcur) / (xpre - xcur), dblk = (fblk - fcur) / (xblk - xcur);
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre));
            }
            if (2 * std::fabs(stry) < std::min(std::fabs(spre), 3 * std::fabs(sbis) - delta)) { spre = scur; scur = stry; }
            else { spre = sbis; scur = sbis; }
        } else { spre = sbis; scur = sbis; }
        xpre = xcur; fpre = fcur;
        if (std::fabs(scur) > delta) xcur += scur; else xcur += (sbis > 0 ? delta : -delta);
        fcur = f(xcur);
    }
    ok = false; return xcur;
}

// ---------------------------------------------------------------- thorne2004 (M = 0 only)
namespace thorne {
enum Br { H, A, B, P };
inline double lagrange_tof(double mu, double s, double c, double a, double mp, Br br) {
    if (br == H) {
        const double al = 2 * std::asinh(std::sqrt(-s / (2 * a))), be = 2 * std::asinh(std::sqrt((c - s) / (2 * a)));
        return std::sqrt(-a * -a * -a / mu) * (std::sinh(al) - al + mp * (std::sinh(be) - be));
    }
    const double al = 2 * std::asin(std::sqrt(s / (2 * a))), be = 2 * std::asin(std::sqrt((s - c) / (2 * a)));
    if (br == A) return std::sqrt(a * a * a / mu) * (al - std::sin(al) + mp * (be - std::sin(be)));
    return std::sqrt(a * a * a / mu) * (2 * M_PI - (al - std::sin(al)) + mp * (be - std::sin(be)));
}
inline int solve(double mu, const double r1[3], const double r2[3], double tof, double* v1, double* v2, Tol t = {}) {
    const double d[3] = {r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]};
    const double r1n = nrm(r1), r2n = nrm(r2), cn = nrm(d), s = (r1n + r2n + cn) / 2;
    const double dth = transfer_angle(r1, r2);
    const double mp = dth < M_PI ? -1 : 1;
    const double k = (s - cn) / s;
    const double t_p = (std::sqrt(2.0) / 3) * std::sqrt(s * s * s / mu) * (1 + mp * std::pow(k, 1.5));
    const double bm = 2 * std::asin(std::sqrt((s - cn) / s));
    const double t_min = std::sqrt((s / 2) * (s / 2) * (s / 2) / mu) * (M_PI + mp * (bm - std::sin(bm)));
    double a; Br br;
    if (isclose(tof, t_p, t.atol, t.rtol)) { a = INFINITY; br = P; }
    else {
        double lo, up;
        if (tof < t_p) {
            br = H; lo = -s / 2; up = -EPS * s;
            for (int g = 0; lagrange_tof(mu, s, cn, lo, mp, H) < tof; ++g) { lo *= 2; if (g > 2000) return 0; }
        } else {
            br = tof < t_min ? A : B; lo = s / 2 * (1 + EPS); up = s;
            if (br == A) { for (int g = 0; lagrange_tof(mu, s, cn, up, mp, br) > tof; ++g) { up *= 2; if (g > 2000) return 0; } }
            else { for (int g = 0; lagrange_tof(mu, s, cn, up, mp, br) < tof; ++g) { up *= 2; if (g > 2000) return 0; } }
        }
        bool ok;
        a = brentq([&](double aa) { return lagrange_tof(mu, s, cn, aa, mp, br) - tof; }, lo, up, t.atol, t.rtol, t.maxiter, ok);
        if (!ok) return 0;
    }
    double x = br == P ? 1.0 : std::sqrt(1 - s / (2 * a));
    if (br == B) x = -x;
    double i1[3], i2[3], ih[3], t1[3], t2[3];
    for (int j = 0; j < 3; ++j) { i1[j] = r1[j] / r1n; i2[j] = r2[j] / r2n; }
    cross(i1, i2, ih); const double hn = nrm(ih); for (double& v : ih) v /= hn;
    double ll = std::sqrt(1 - cn / s);
    if (ih[2] < 0) { ll = -ll; cross(i1, ih, t1); cross(i2, ih, t2); }
    else { cross(ih, i1, t1); cross(ih, i2, t2); }
    const double y = std::sqrt(1 - ll * ll * (1 - x * x));   // get_y_from_x uses the same signed lambda
    const double gamma = std::sqrt(mu * s / 2), rho = (r1n - r2n) / cn, sigma = std::sqrt(1 - rho * rho);
    const double Vr1 = gamma * ((ll * y - x) - rho * (ll * y + x)) / r1n, Vr2 = -gamma * ((ll * y - x) + rho * (ll * y + x)) / r2n;
    const double Vt1 = gamma * sigma * (y + ll * x) / r1n, Vt2 = gamma * sigma * (y + ll * x) / r2n;
    for (int j = 0; j < 3; ++j) { v1[j] = Vr1 * i1[j] + Vt1 * t1[j]; v2[j] = Vr2 * i2[j] + Vt2 * t2[j]; }
    return std::isfinite(v1[0] + v1[1] + v1[2] + v2[0] + v2[1] + v2[2]);
}
}  // namespace thorne

// ---------------------------------------------------------------- der2011
namespace der {
inline double compute_y(double sigma, double x) {
    const double y = std::sqrt(std::max(0.0, 1 - sigma * sigma * (1 - x * x)));
    return sigma == 0 ? y : std::copysign(y, sigma);
}
inline double acot_y(double y) { return y >= 0 ? std::acos(std::min(1.0, std::max(-1.0, y))) : -std::acos(std::min(1.0, std::max(-1.0, -y))); }
inline double acoth_sun(double u) { return u >= 0 ? std::acosh(u) : -std::acosh(-u); }
inline double tof_ell(double, double x, double y, int M) {
    const double omx2 = 1 - x * x, omy2 = 1 - y * y;
    return (std::acos(std::min(1.0, std::max(-1.0, x))) - acot_y(y) - x * std::sqrt(omx2) + y * std::sqrt(std::max(0.0, omy2)) + M * M_PI) / std::pow(omx2, 1.5);
}
inline double tof_hyp(double, double x, double y) {
    const double x2m1 = x * x - 1, y2m1 = y * y - 1;
    return (-acoth_sun(x) + acoth_sun(y) + x * std::sqrt(x2m1) - y * std::sqrt(std::max(0.0, y2m1))) / std::pow(x2m1, 1.5);
}
inline double tof_ell_p(double sigma, double x, double y, double tof) { return (3 * x * tof - 2 * (1 - sigma * sigma * sigma * x / y)) / (1 - x * x); }
inline double tof_ell_pp(double sigma, double x, double y, double dtof) {
    const double xs = x != 0.0 ? x : EPS;
    return ((1 + 4 * xs * xs) * dtof + 2 * (1 - std::pow(sigma, 5) * xs * xs * xs / (y * y * y))) / (xs * (1 - xs * xs));
}
inline double laguerre(double x, double f, double df, double d2f) {
    for (int n = 2; n < 13; ++n) {
        const double disc = (n - 1.0) * (n - 1.0) * df * df - n * (n - 1.0) * f * d2f;
        if (disc < 0) continue;
        const double den = df + std::copysign(std::sqrt(disc), df);
        if (den == 0) continue;
        const double cand = x - n * f / den;
        if (-1e300 < cand && cand < 1e300) return cand;
    }
    return 2.0;
}
inline double phi(double u) {
    const double st = std::sqrt(std::max(0.0, 1 - u * u));
    if (u == 0) u = EPS;
    return acot_y(u) - (2 + u * u) * st / (3 * u);
}
inline bool minimum_time(double sigma, int M, const Tol& t, double& tmin) {
    auto eq = [&](double x) { return phi(compute_y(sigma, x)) - phi(x) - M * M_PI; };
    bool ok; double x = brentq(eq, EPS, 1 - EPS, t.atol, t.rtol, t.maxiter, ok);
    if (ok) { const double y = compute_y(sigma, x); tmin = 2 * (1 / x - sigma * sigma * sigma / y) / 3; return true; }
    x = 0.1;
    for (int i = 0; i < t.maxiter; ++i) {
        const double y = compute_y(sigma, x), p = eq(x);
        const double dp = 2 * (1 - x * x) * (1 - std::pow(sigma, 5) * x * x * x / (y * y * y)) / (3 * x * x);
        if (std::fabs(p) <= t.atol + t.rtol * M * M_PI) { tmin = 2 * (1 / x - sigma * sigma * sigma / y) / 3; return true; }
        x -= p / dp; x = std::min(0.999999, std::max(EPS, x));
    }
    return false;
}
inline int solve(double mu, const double r1[3], const double r2[3], double tof, int M, bool low, double* v1, double* v2, Tol t = {}) {
    const double d[3] = {r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]};
    const double r1n = nrm(r1), r2n = nrm(r2), cn = nrm(d);
    const double psi = transfer_angle(r1, r2);
    if (psi == 0 || psi == M_PI) return 0;
    const double m = r1n + r2n + cn, n = r1n + r2n - cn;
    const double sigma = 2 * std::sqrt(r1n * r2n) * std::cos(psi / 2) / m;
    const double tau = 4 * tof * std::sqrt(mu / (m * m * m));
    const double tau_p = 2 * (1 - sigma * sigma * sigma) / 3;
    if (M > 0 && tau <= tau_p) return 0;
    if (M > 0) { double tm; if (!minimum_time(sigma, M, t, tm) || tau < tm) return 0; }
    double x, y;
    if (M == 0 && isclose(tau, tau_p, t.atol, t.rtol)) { x = 1.0; y = sigma; }
    else {
        const bool ell = M > 0 || tau > tau_p;
        double x0;
        if (M == 0) {
            const double tme = M * M_PI + std::acos(std::min(1.0, std::max(-1.0, sigma))) + sigma * std::sqrt(std::max(0.0, 1 - sigma * sigma));
            x0 = (ell && tau > tme) ? -0.5 : 0.5;
        } else x0 = low ? 0.5 : -0.5;
        bool fallback = true;
        if (ell) {
            x = x0;
            for (int it = 1; it <= t.maxiter; ++it) {
                y = compute_y(sigma, x);
                const double tv = tof_ell(sigma, x, y, M), f = tv - tau;
                if (std::fabs(f) <= t.atol + t.rtol * std::fabs(tau)) { fallback = false; break; }
                const double dt = tof_ell_p(sigma, x, y, tv), d2t = tof_ell_pp(sigma, x, y, dt);
                const double xn = laguerre(x, f, dt, d2t);
                if (std::fabs(xn) >= 1) break;
                x = xn;
            }
            if (fallback) {
                const double lo = x0 < 0 ? -1 + EPS : 0.0, up = x0 < 0 ? 0.0 : 1 - EPS;
                bool ok; x = brentq([&](double xx) { return tof_ell(sigma, xx, compute_y(sigma, xx), M) - tau; }, lo, up, t.atol, t.rtol, t.maxiter, ok);
                if (!ok) return 0;
                y = compute_y(sigma, x);
            }
        } else {
            x = std::max(1.1, x0 + 1.0);
            for (int it = 1; it <= t.maxiter; ++it) {
                y = compute_y(sigma, x);
                const double tv = tof_hyp(sigma, x, y), f = tv - tau;
                if (std::fabs(f) <= t.atol + t.rtol * std::fabs(tau)) { fallback = false; break; }
                const double st = 1.4901161193847656e-08 * std::max(1.0, std::fabs(x));
                const double xm = std::max(1.0 + EPS, x - st), xp = x + st;
                const double fm = tof_hyp(sigma, xm, compute_y(sigma, xm)), f0 = tof_hyp(sigma, x, y), fp = tof_hyp(sigma, xp, compute_y(sigma, xp));
                const double d1 = (fp - fm) / (xp - xm), d2 = 2 * ((fp - f0) / (xp - x) - (f0 - fm) / (x - xm)) / (xp - xm);
                const double xn = laguerre(x, f, d1, d2);
                if (xn <= 1.0) break;
                x = std::max(1.0 + EPS, xn);
            }
            if (fallback) {
                const double lo = 1.0 + 1.4901161193847656e-08; double up = 2.0;
                auto eq = [&](double xx) { return tof_hyp(sigma, xx, compute_y(sigma, xx)) - tau; };
                for (int g = 0; eq(up) > 0; ++g) { up *= 2; if (g > 2000) return 0; }
                bool ok; x = brentq(eq, lo, up, t.atol, t.rtol, t.maxiter, ok);
                if (!ok) return 0;
                y = compute_y(sigma, x);
            }
        }
    }
    const double sm = std::sqrt(mu);
    const double vc = sm * (y / std::sqrt(n) + x / std::sqrt(m)), vr = sm * (y / std::sqrt(n) - x / std::sqrt(m));
    for (int j = 0; j < 3; ++j) {
        const double ic = d[j] / cn;
        v1[j] = vc * ic + vr * r1[j] / r1n; v2[j] = vc * ic - vr * r2[j] / r2n;
    }
    return std::isfinite(v1[0] + v1[1] + v1[2] + v2[0] + v2[1] + v2[2]);
}
}  // namespace der
}  // namespace lh
