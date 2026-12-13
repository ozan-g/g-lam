// SPDX-License-Identifier: GPL-3.0-only AND AGPL-3.0-only
// The lamberthub ports are under GPL-3.0 (LICENSES/GPL-3.0.txt), the Vallado ports under AGPL-3.0
// (LICENSES/AGPL-3.0.txt), as their originals are. Benchmark harness only; not part of the g-lam library.
// C++ ports of classical and recent Lambert solvers, for benchmarking only.
//
// Source: lamberthub (J. Martinez Garrido et al., GPL-3.0), commit 5010709 (2026-10-24),
// https://github.com/jorgepiloto/lamberthub . Ported line by line from the Python/numba code;
// each routine says what (if anything) was changed and why. Because the source is GPL-3.0, this
// file is a GPL-3.0 derived work (and, for the Vallado ports below, AGPL-3.0). It is kept in
// src/baselines/ (benchmark harness only), is never linked into g-lam's library, and is distributed
// under those licences, not under g-lam's Apache-2.0 (see THIRD_PARTY.md).
//
// Common changes, applied identically to every port (fairness):
//  * Transfer angle from atan2(|r1 x r2|, r1.r2) instead of acos(r1.r2/(R1 R2)), exactly as was
//    done for Gooding (the acos form loses accuracy near 0, pi, 2 pi; it is not part of any of
//    these algorithms).
//  * Tolerances tightened from lamberthub's defaults (atol 1e-5, rtol 1e-7, chosen for a Python
//    library) to near machine precision, so that accuracy is comparable; iteration caps raised.
//    Each solver's "tight" settings are given as default arguments.
//  * Failures (non-convergence, invalid intermediate values) return 0 instead of raising.
//  * numba's fastmath is not reproduced; everything is compiled with the harness's flags.
// All routines: zero revolutions unless stated, prograde = counter-clockwise about +z.
#pragma once
#include <cmath>
#include <complex>

namespace classic {

namespace detail {
inline double norm(const double a[3]) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
inline double dot(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline void cross(const double a[3], const double b[3], double c[3]) {
    c[0] = a[1] * b[2] - a[2] * b[1]; c[1] = a[2] * b[0] - a[0] * b[2]; c[2] = a[0] * b[1] - a[1] * b[0];
}
// prograde transfer angle in [0, 2 pi) from a to b (lamberthub get_transfer_angle, atan2 form)
inline double transfer_angle(const double a[3], const double b[3]) {
    double h[3]; cross(a, b, h);
    const double th = std::atan2(norm(h), dot(a, b));
    return h[2] >= 0 ? th : 2 * M_PI - th;
}
}  // namespace detail

// ------------------------------------------------------------------ Vallado ----------------
// Vallado's own C++ AstroLib (CelesTrak/fundamentals-of-astrodynamics, AGPL-3.0, commit 8605af6,
// 2026-11-23), software/cpp/astrolib/AstroLib/AstroLib.cpp: lambertuniv (universal variables,
// Newton on psi with bisection fallback; Vallado 2013 Alg. 58), lambertbattin (Battin's method,
// Vallado 2013 Alg. 61) and lambhodograph, zero-revolution paths, ported line by line.
// (lamberthub's vallado2013 is poliastro's re-implementation and its battin1984 contains sign
// errors -- it converges to wrong solutions, ~1e-3 relative error, see docs/benchmark_fairness.md
// -- so the author's own code is used instead.)
// Changes: Vallado's constants are in km and s; the two dimensional tolerances are made
//   relative so the port works in any units: the TOF test |dt_new - dt| < 1e-7 s becomes
//   < rtol*dt (rtol 1e-14), and the 180-degree test |vara| > 0.2 km becomes
//   |vara| > 3e-5 sqrt(R1 R2) (0.2 km at LEO radius). The Earth-tuned starting psi from
//   log(dtsec) is kept. lambertuniv's 40-iteration cap is raised to 100. The near-0/360 degree
//   branch of lambhodograph needs an input velocity v1 to fix the orbit normal; the normal of
//   r1 x r2 (prograde) is used instead. Error returns become 0.
namespace vallado {
inline void c2c3(double z, double& c2, double& c3) {
    const double small = 0.00000001;
    if (z > small) { const double q = std::sqrt(z); c2 = (1.0 - std::cos(q)) / z; c3 = (q - std::sin(q)) / (q * q * q); }
    else if (z < -small) { const double q = std::sqrt(-z); c2 = (1.0 - std::cosh(q)) / z; c3 = (std::sinh(q) - q) / (q * q * q); }
    else { c2 = 0.5; c3 = 1.0 / 6.0; }
}
inline double fact(int n) { double f = 1; for (int i = 2; i <= n; ++i) f *= i; return f; }

inline double kbattin(double v) {
    static const double d[21] = {1.0 / 3.0, 4.0 / 27.0, 8.0 / 27.0, 2.0 / 9.0, 22.0 / 81.0, 208.0 / 891.0, 340.0 / 1287.0,
        418.0 / 1755.0, 598.0 / 2295.0, 700.0 / 2907.0, 928.0 / 3591.0, 1054.0 / 4347.0, 1330.0 / 5175.0, 1480.0 / 6075.0,
        1804.0 / 7047.0, 1978.0 / 8091.0, 2350.0 / 9207.0, 2548.0 / 10395.0, 2968.0 / 11655.0, 3190.0 / 12987.0, 3658.0 / 14391.0};
    double delold = 1.0, termold = d[0], sum1 = termold;
    for (int i = 1; i <= 20 && std::fabs(termold) > 0.000000001; ++i) {
        const double del = 1.0 / (1.0 + d[i] * v * delold);
        const double term = termold * (del - 1.0);
        sum1 += term; delold = del; termold = term;
    }
    return sum1;
}
inline double seebattin(double v2) {
    static const double c1[20] = {9.0 / 7.0, 16.0 / 63.0, 25.0 / 99.0, 36.0 / 143.0, 49.0 / 195.0, 64.0 / 255.0, 81.0 / 323.0,
        100.0 / 399.0, 121.0 / 483.0, 144.0 / 575.0, 169.0 / 675.0, 196.0 / 783.0, 225.0 / 899.0, 256.0 / 1023.0, 289.0 / 1155.0,
        324.0 / 1295.0, 361.0 / 1443.0, 400.0 / 1599.0, 441.0 / 1763.0, 484.0 / 1935.0};
    // (Vallado's function also evaluates a forward continued fraction whose result is unused; omitted.)
    const double sqrtopv = std::sqrt(1.0 + v2);
    const double eta = v2 / ((1.0 + sqrtopv) * (1.0 + sqrtopv));
    const int ktr = 19;
    double term2 = 1.0 + c1[ktr] * eta;
    for (int i = 0; i <= ktr - 1; ++i) term2 = 1.0 + c1[ktr - i] * eta / term2;
    return 8.0 * (1.0 + sqrtopv) / (3.0 + (1.0 / (5.0 + eta + ((9.0 / 7.0) * eta / term2))));
}
inline void hodograph(const double r1[3], const double r2[3], double p, double ecc, double dnu, double mu, double v1t[3], double v2t[3]) {
    using namespace detail;
    const double oop = 1.0 / p, R1 = norm(r1), R2 = norm(r2), o1 = 1.0 / R1, o2 = 1.0 / R2;
    const double eps = 0.001 / R2;
    const double a = mu * (o1 - oop);
    const double b = (mu * ecc * oop) * (mu * ecc * oop) - a * a;
    double x1 = b <= 0.0 ? 0.0 : -std::sqrt(b), nv[3], rr[3];
    cross(r1, r2, rr);
    const double rrn = norm(rr);
    for (int i = 0; i < 3; ++i) nv[i] = rr[i] / rrn;
    if (std::fabs(std::sin(dnu)) < eps) {
        if (nv[2] < 0) for (double& q : nv) q = -q;  // prograde normal (replaces Vallado's use of an input v1)
    } else {
        const double y2a = mu * oop - x1 * std::sin(dnu) + a * std::cos(dnu);
        const double y2b = mu * oop + x1 * std::sin(dnu) + a * std::cos(dnu);
        if (std::fabs(mu * o2 - y2b) < std::fabs(mu * o2 - y2a)) x1 = -x1;
        if (std::fmod(dnu, 2 * M_PI) > M_PI) for (double& q : nv) q = -q;
    }
    double c1[3], c2[3]; cross(nv, r1, c1); cross(nv, r2, c2);
    const double x2 = x1 * std::cos(dnu) + a * std::sin(dnu);
    const double sp = std::sqrt(mu * p);
    for (int i = 0; i < 3; ++i) {
        v1t[i] = (sp * o1) * ((x1 / mu) * r1[i] + c1[i] * o1);
        v2t[i] = (sp * o2) * ((x2 / mu) * r2[i] + c2[i] * o2);
    }
}
// lambertbattin, nrev = 0. Returns 1 on convergence.
inline int battin(const double r1[3], const double r2[3], double dtsec, double mu, double v1t[3], double v2t[3], int* iters = nullptr) {
    using namespace detail;
    const double small = 0.0000000001;
    const double R1 = norm(r1), R2 = norm(r2);
    double cdn = dot(r1, r2) / (R1 * R2);
    if (std::fabs(cdn) > 1.0) cdn = cdn > 0 ? 1.0 : -1.0;
    double rc[3]; cross(r1, r2, rc);
    const bool longway = rc[2] < 0;  // prograde: dm = 'L' iff the transfer angle exceeds pi
    const double sdn = (longway ? -1.0 : 1.0) * norm(rc) / (R1 * R2);
    double dnu = std::atan2(sdn, cdn);
    if (dnu < 0.0) dnu = 2.0 * M_PI + dnu;
    const double chord = std::sqrt(R1 * R1 + R2 * R2 - 2.0 * R1 * R2 * cdn);
    const double s = (R1 + R2 + chord) * 0.5;
    const double eps = R2 / R1 - 1.0;
    const double lam = 1.0 / s * std::sqrt(R1 * R2) * std::cos(dnu * 0.5);
    const double l = std::pow((1.0 - lam) / (1.0 + lam), 2);
    const double m = 8.0 * mu * dtsec * dtsec / (s * s * s * std::pow(1.0 + lam, 6));
    double xn = l, x = 10.0, y = 0.0;
    int loops = 1;
    while (std::fabs(xn - x) >= small && loops <= 30) {
        x = xn;
        const double tempx = seebattin(x);
        const double denom = 1.0 / ((1.0 + 2.0 * x + l) * (4.0 * x + tempx * (3.0 + x)));
        const double h1 = std::pow(l + x, 2) * (1.0 + 3.0 * x + tempx) * denom;
        const double h2 = m * (x - l + tempx) * denom;
        const double b = 0.25 * 27.0 * h2 / std::pow(1.0 + h1, 3);
        const double u = 0.5 * b / (1.0 + std::sqrt(1.0 + b));
        const double k2 = kbattin(u);
        y = ((1.0 + h1) / 3.0) * (2.0 + std::sqrt(1.0 + b) / (1.0 + 2.0 * u * k2 * k2));
        xn = std::sqrt(std::pow((1.0 - l) * 0.5, 2) + m / (y * y)) - (1.0 + l) * 0.5;
        ++loops;
        if (std::isnan(y)) { y = 75.0; xn = 1.0; }
    }
    if (iters) *iters = loops - 1;
    if (loops >= 30) return 0;
    const double sh = std::sin(dnu * 0.5);
    const double p = (2.0 * R1 * R2 * y * y * std::pow(1.0 + x, 2) * sh * sh) / (m * s * std::pow(1.0 + lam, 2));
    const double ecc = std::sqrt((eps * eps + 4.0 * R2 / R1 * sh * sh * std::pow((l - x) / (l + x), 2)) / (eps * eps + 4.0 * R2 / R1 * sh * sh));
    hodograph(r1, r2, p, ecc, dnu, mu, v1t, v2t);
    return std::isfinite(v1t[0] + v2t[0]) ? 1 : 0;
}
// lambertuniv, nrev = 0 (falls back to lambertbattin near 180 degrees, as Vallado's code does).
inline int solve(const double r1[3], const double r2[3], double dtsec, double mu, double v1t[3], double v2t[3],
                 double rtol = 1e-14, int numiter = 100, int* iters = nullptr) {
    using namespace detail;
    const double small = 0.0000001, dtol = rtol * dtsec;
    const double R1 = norm(r1), R2 = norm(r2);
    const double cdn = dot(r1, r2) / (R1 * R2);
    double rc[3]; cross(r1, r2, rc);
    const bool longway = rc[2] < 0;
    const double vara = (longway ? -1.0 : 1.0) * std::sqrt(R1 * R2 * (1.0 + cdn));
    double lower = -16.0 * M_PI * M_PI, upper = 4.0 * M_PI * M_PI;
    double psiold = (std::log(dtsec) - 9.61202327) / 0.10918231;
    if (psiold > upper) psiold = upper - M_PI;
    double c2, c3; c2c3(psiold, c2, c3);
    const double oosqrtmu = 1.0 / std::sqrt(mu);
    double y = std::fabs(c2) > small ? R1 + R2 - (vara * (1.0 - psiold * c3) / std::sqrt(c2)) : R1 + R2;
    double xold = std::fabs(c2) > small ? std::sqrt(y / c2) : 0.0;
    double xc = xold * xold * xold;
    double dtold = (xc * c3 + vara * std::sqrt(y)) * oosqrtmu;
    if (!(std::fabs(vara) > 3e-5 * std::sqrt(R1 * R2))) return battin(r1, r2, dtsec, mu, v1t, v2t, iters);
    int loops = 0, ynegktr = 1;
    double dtnew = -10.0, psinew;
    while (std::fabs(dtnew - dtsec) >= dtol && loops < numiter && ynegktr <= 10) {
        y = std::fabs(c2) > small ? R1 + R2 - (vara * (1.0 - psiold * c3) / std::sqrt(c2)) : R1 + R2;
        if (vara > 0.0 && y < 0.0) {
            ynegktr = 1;
            while (y < 0.0 && ynegktr < 10) {
                psinew = 0.8 * (1.0 / c3) * (1.0 - (R1 + R2) * std::sqrt(c2) / vara);
                c2c3(psinew, c2, c3);
                psiold = psinew; lower = psiold;
                y = std::fabs(c2) > small ? R1 + R2 - vara * (1.0 - psiold * c3) / std::sqrt(c2) : R1 + R2;
                ++ynegktr;
            }
        }
        ++loops;
        if (ynegktr < 10) {
            xold = std::fabs(c2) > small ? std::sqrt(y / c2) : 0.0;
            xc = xold * xold * xold;
            dtnew = (xc * c3 + vara * std::sqrt(y)) * oosqrtmu;
            double c2dot, c3dot;
            if (std::fabs(psiold) > 1e-5) {
                c2dot = 0.5 / psiold * (1.0 - psiold * c3 - 2.0 * c2);
                c3dot = 0.5 / psiold * (c2 - 3.0 * c3);
            } else {
                const double p2 = psiold * psiold;
                c2dot = -1.0 / fact(4) + 2.0 * psiold / fact(6) - 3.0 * p2 / fact(8) + 4.0 * p2 * psiold / fact(10) - 5.0 * p2 * p2 / fact(12);
                c3dot = -1.0 / fact(5) + 2.0 * psiold / fact(7) - 3.0 * p2 / fact(9) + 4.0 * p2 * psiold / fact(11) - 5.0 * p2 * p2 / fact(13);
            }
            const double dtdpsi = (xc * (c3dot - 3.0 * c3 * c2dot / (2.0 * c2)) + vara / 8.0 * (3.0 * c3 * std::sqrt(y) / c2 + vara / xold)) / std::sqrt(mu);
            psinew = psiold - (dtnew - dtsec) / dtdpsi;
            if (psinew > upper || psinew < lower) {
                if (dtold < dtsec) lower = psiold; else upper = psiold;
                psinew = (upper + lower) * 0.5;
            }
            c2c3(psinew, c2, c3);
            psiold = psinew;
            dtold = dtnew;
            if (std::fabs(dtnew - dtsec) < dtol && loops == 1) dtnew = dtsec - 1.0;
        }
        ynegktr = 1;
    }
    if (iters) *iters = loops;
    if (loops >= numiter || ynegktr >= 10) return 0;
    const double f = 1.0 - y / R1, gdot = 1.0 - y / R2, g = 1.0 / (vara * std::sqrt(y / mu));
    for (int i = 0; i < 3; ++i) { v1t[i] = (r2[i] - f * r1[i]) * g; v2t[i] = (gdot * r2[i] - r1[i]) * g; }
    return std::isfinite(v1t[0] + v2t[0]) ? 1 : 0;
}
}  // namespace vallado

// ------------------------------------------------------------------ Avanzini ---------------
// avanzini2008: transverse-eccentricity formulation, secant method on log(TOF).
// Change: velocities from the Lagrange coefficients of the converged orbit (p, transfer angle)
//         instead of lamberthub's classical elements -> state conversion (coe2rv); this is
//         mathematically identical and cheaper, i.e. it can only favour Avanzini. Tolerances
//         atol 0, rtol 1e-14 (were 1e-5, 1e-7); maxiter 100.
namespace avanzini {
inline double kepler_from_nu(double nu, double ecc) {
    if (ecc < 1) {
        const double E = 2 * std::atan(std::sqrt((1 - ecc) / (1 + ecc)) * std::tan(nu / 2));
        return E - ecc * std::sin(E);
    }
    if (ecc == 1) { const double B = std::tan(nu / 2); return B + B * B * B / 3; }
    const double H = 2 * std::atanh(std::sqrt((ecc - 1) / (ecc + 1)) * std::tan(nu / 2));
    return ecc * std::sinh(H) - H;
}
struct Geo { double R1, R2, c, dth, wc, eF, aF, pF, eH, eP; };
inline double eccT_at_x(const Geo& g, double x) {
    if (g.dth > M_PI) {
        const double X = std::exp((1 / g.eH + 1 / g.eP) * x);
        return g.eP * g.eH * (X - 1) / (g.eP + g.eH * X);
    }
    return g.eP * (1 - std::exp(-x / g.eP));
}
inline void eap(const Geo& g, double eT, double& e, double& a, double& p) {
    e = std::sqrt(eT * eT + g.eF * g.eF);
    p = g.pF - eT * g.R1 * g.R2 * std::sin(g.dth) / g.c;
    a = p / (1 - g.eF * g.eF - eT * eT);
}
inline double tof_at_eccT(const Geo& g, double eT, double mu) {
    double e, a, p; eap(g, eT, e, a, p);
    const double w = std::atan2(g.eF * std::sin(g.wc) + eT * std::cos(g.wc), g.eF * std::cos(g.wc) - eT * std::sin(g.wc));
    const double nu1 = -w, nu2 = nu1 + g.dth;
    const double dM = kepler_from_nu(nu2, e) - kepler_from_nu(nu1, e);
    if (e < 1) {
        double t = std::sqrt(a * a * a / mu) * dM;
        if (t < 0) t += 2 * M_PI * std::sqrt(a * a * a / mu);
        return t;
    }
    if (e == 1) { const double t = 0.5 * std::sqrt(p * p * p / mu) * dM; return t < 0 ? INFINITY : t; }
    return std::sqrt(-a * a * a / mu) * dM;
}
inline int solve(const double r1[3], const double r2[3], double tof, double mu, double v1[3], double v2[3],
                 double atol = 0.0, double rtol = 1e-14, int maxiter = 100, int* iters = nullptr) {
    using namespace detail;
    Geo g;
    g.R1 = norm(r1); g.R2 = norm(r2);
    const double d[3] = {r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]};
    g.c = norm(d);
    g.dth = transfer_angle(r1, r2);
    if (g.dth == 0) return 0;
    {   // angle from r1 to the chord, with the prograde sense of r1 x r2 (lamberthub get_geometry)
        double h[3]; cross(r1, d, h);
        const double th = std::atan2(norm(h), dot(r1, d));
        g.wc = h[2] >= 0 ? th : 2 * M_PI - th;
    }
    g.eF = (g.R1 - g.R2) / g.c; g.aF = (g.R1 + g.R2) / 2; g.pF = g.aF * (1 - g.eF * g.eF);
    const double emax = -1 / std::cos(g.dth / 2);
    g.eH = g.dth > M_PI ? std::sqrt(emax * emax - g.eF * g.eF) : INFINITY;
    g.eP = std::sqrt(1 - g.eF * g.eF);
    const double tref = std::sqrt(g.R1 * g.R1 * g.R1 / mu);
    auto F = [&](double x) { return std::log(tof_at_eccT(g, eccT_at_x(g, x), mu) / tref) - std::log(tof / tref); };
    double x0 = 0.0, f0 = F(x0), x1 = 1e-4, f1 = F(x1), xs = NAN;
    int it = 1;
    for (; it <= maxiter; ++it) {
        if (f1 == f0) { xs = 0.5 * (x1 + x0); break; }
        const double xn = x1 - f1 * (x1 - x0) / (f1 - f0);
        if (std::fabs(xn - x1) <= atol + rtol * std::fabs(xn)) { xs = xn; break; }
        x0 = x1; f0 = f1; x1 = xn; f1 = F(xn);
        if (!std::isfinite(f1)) break;
    }
    if (iters) *iters = it;
    if (!std::isfinite(xs)) return 0;
    double e, a, p; eap(g, eccT_at_x(g, xs), e, a, p);
    if (!(p > 0)) return 0;
    const double cd = std::cos(g.dth), sd = std::sin(g.dth);
    const double f = 1 - g.R2 / p * (1 - cd), gg = g.R1 * g.R2 * sd / std::sqrt(mu * p), gd = 1 - g.R1 / p * (1 - cd);
    for (int i = 0; i < 3; ++i) { v1[i] = (r2[i] - f * r1[i]) / gg; v2[i] = (gd * r2[i] - r1[i]) / gg; }
    return std::isfinite(v1[0] + v2[0]) ? 1 : 0;
}
}  // namespace avanzini

// -------------------------------------------------------------------- Gauss ----------------
// gauss1809: Gauss's method (series X(x), successive substitution); valid only for small
// transfer angles. Change: atol 1e-14 (was 1e-5); the final-velocity f-dot uses the textbook
// -1/R1 - 1/R2 (lamberthub has -1/R1 - 1/R1, a typo that corrupts v2 whenever R1 != R2).
namespace gauss {
inline int solve(const double r1[3], const double r2[3], double tof, double mu, double v1[3], double v2[3],
                 double atol = 1e-14, int maxiter = 250, int* iters = nullptr) {
    using namespace detail;
    const double R1 = norm(r1), R2 = norm(r2);
    const double dth = transfer_angle(r1, r2);
    if (dth == 0 || dth == M_PI) return 0;
    const double ch = std::cos(dth / 2);
    const double s = (R1 + R2) / (4 * std::sqrt(R1 * R2) * ch) - 0.5;
    const double wq = 2 * std::sqrt(R1 * R2) * ch;
    const double w = mu * tof * tof / (wq * wq * wq);
    double y0 = 1.0, x = 0; int it = 1; bool ok = false;
    for (; it <= maxiter; ++it) {
        x = w / (y0 * y0) - s;
        double coeff = 1.0, X = coeff;
        for (int n = 3; n < 53; ++n) { coeff = coeff * (2 * n) / (2 * n - 1) * x; X += coeff; }
        X *= 4.0 / 3.0;
        const double y = 1 + X * (s + x);
        if (!std::isfinite(y)) break;
        if (std::fabs(y - y0) <= atol) { ok = true; break; }
        y0 = y;
    }
    if (iters) *iters = it;
    if (!ok) return 0;
    double dE;
    if (x > 0) dE = 2 * std::acos(1 - 2 * x);
    else if (x == 0) return 0;
    else dE = 2 * std::acosh(1 - 2 * x);
    const double cd = std::cos(dth);
    const double p = R1 * R2 * (1 - cd) / (R1 + R2 - 2 * std::sqrt(R1 * R2) * ch * std::cos(dE / 2));
    const double f = 1 - R2 * (1 - cd) / p;
    const double g = R1 * R2 * std::sin(dth) / std::sqrt(mu * p);
    const double fd = std::sqrt(mu / p) * std::tan(dth / 2) * ((1 - cd) / p - 1 / R1 - 1 / R2);
    const double gd = 1 - R1 * (1 - cd) / p;
    for (int i = 0; i < 3; ++i) { v1[i] = (r2[i] - f * r1[i]) / g; }
    for (int i = 0; i < 3; ++i) { v2[i] = fd * r1[i] + gd * v1[i]; }
    return std::isfinite(v1[0] + v2[0]) ? 1 : 0;
}
}  // namespace gauss

// ---------------------------------------------------------------- McElreath -----------------
// mcelreath2025: McElreath, Down, Majji (2025), universal approach with a complex-valued
// variable (hyperbolic transfers on the imaginary axis), Householder/Halley iterations.
// Zero and multiple revolutions (low_path selects the branch, as in lamberthub).
// Change: atol 0 and rtol 1e-14 in the parabolic short-cut (lamberthub's default atol 1e-5
// returns the parabola for any TOF within 1e-5 of it). The iteration tolerance keeps the
// authors' rule min(rtol, 1e-10).
namespace mcelreath {
using cd = std::complex<double>;
// numpy keeps exact (signed) zeros when x lies on the imaginary axis (hyperbolic transfers), so
// sqrt(alpha) always takes the principal branch there. std::complex arithmetic leaves ~1e-18
// residues whose sign flips the branch of sqrt and derails the iteration. snap() removes such
// residues (relative 1e-13), reproducing the Python behaviour; it is applied to alpha and to x.
inline cd snap(cd z) {
    const double a = std::abs(z);
    return cd(std::fabs(z.real()) <= 1e-13 * a ? 0.0 : z.real(), std::fabs(z.imag()) <= 1e-13 * a ? 0.0 : z.imag());
}
inline double par_tof(double rs, double m) { const double chi = std::sqrt(2 * (rs - 2 * m)); return m * chi + chi * chi * chi / 6; }
inline cd tof_eq(cd x, double rs, double m) {
    const cd u0 = std::cos(x), u0s = std::cos(0.5 * x);
    const cd alpha = snap((1.0 - u0) / (rs - 2 * m * u0s));
    const cd ai = 1.0 / alpha, as = std::sqrt(alpha), asi = 1.0 / as;
    const cd u1s = std::sin(0.5 * x) * asi;
    const cd u3 = (x * asi - std::sin(x) * asi) * ai;
    return 2.0 * u1s * m + u3;
}
inline void tof_full(cd x, double rs, double m, cd& t, cd& t1, cd& t2, cd& t3) {
    const cd u0 = std::cos(x), u0s = std::cos(0.5 * x);
    const cd alpha = snap((1.0 - u0) / (rs - 2 * m * u0s));
    const cd ai = 1.0 / alpha, as = std::sqrt(alpha), asi = 1.0 / as;
    const cd u1 = std::sin(x) * asi, u1s = std::sin(0.5 * x) * asi;
    const cd u2 = (1.0 - u0) * ai, u3 = (x * asi - u1) * ai;
    t = 2.0 * u1s * m + u3;
    const cd u1si = 1.0 / u1s;
    const cd ap = 0.5 * u1si * as * (2.0 * u0s - m * alpha);
    const cd app = -0.5 * alpha + (0.5 * u0s * asi - m * as) * ap * u1si;
    const cd appp = (0.25 * m * u1si * u1si * (m * alpha - 0.5 * u0s) - 0.5 * asi * u1si * (0.5 * u0s * ai + m) * ap - 0.75) * ap +
                    0.5 * asi * u1si * (u0s - 2.0 * m * alpha) * app;
    t1 = ai * ((m * u0s + u2) * as - 0.5 * (t + 2.0 * u3) * ap);
    t2 = ai * ((-3.0 * t1 + 2.0 * m * u0s * asi) * ap - 0.75 * t * ai * ap * ap + u1 - 0.5 * m * alpha * u1s - (0.5 * t + u3) * app);
    t3 = ai * (u0 * asi - 0.25 * m * u0s * as -
               ap * (4.5 * t2 + 1.5 * m * u1s + (2.25 * t1 * ai - 0.375 * ai * ai * t * ap) * ap) +
               (2.0 * m * u0s * asi - u2 * asi - 3.5 * t1 + (u3 * ai - 1.75 * t * ai) * ap) * app - (0.5 * t + u3) * appp);
}
inline bool outside(cd x, double lo, double hi) { const double c = x.real() + x.imag(); return c > hi || c < lo; }
inline bool solve_desired(cd& x, double tof, double rs, double m, int M, double lo, double hi, int maxiter, double rtol, int& its) {
    const double tpr = 2 * M_PI * M;
    const double tol = rtol < 1e-10 ? rtol : 1e-10;
    for (int k = 1; k <= maxiter; ++k) {
        cd t, t1, t2, t3; tof_full(x, rs, m, t, t1, t2, t3);
        const cd res = t - tof;
        const cd step = -((6.0 * res * t1 * t1 - 3.0 * res * res * t2) / (6.0 * t1 * t1 * t1 - 6.0 * res * t1 * t2 + res * res * t3));
        const cd xo = x;
        x = snap(x + step);
        if (outside(x, lo, hi)) {
            x = xo - 2.0 * res * t1 / (2.0 * t1 * t1 - res * t2);
            if (outside(x, lo, hi)) {
                x = xo - res / t1;
                if (outside(x, lo, hi)) {
                    const cd rt = -(res / t1);
                    const double sg = (rt.real() + rt.imag()) > 0 ? 1.0 : ((rt.real() + rt.imag()) < 0 ? -1.0 : 0.0);
                    const double b = sg > 0 ? hi : lo;
                    x = xo + 0.5 * (b - xo);
                }
            }
        }
        const double err = std::abs((x - xo) / (x - tpr + 2 * M_PI));
        if (!std::isfinite(err)) return false;
        if (err < tol) { if (std::fabs(x.imag()) < 1e-14) x = cd(x.real(), 0); its += k; return true; }
    }
    return false;
}
inline int solve(const double r1[3], const double r2[3], double tof_in, double mu, int M, bool low_path,
                 double v1[3], double v2[3], double atol = 0.0, double rtol = 1e-14, int maxiter = 35, int* iters = nullptr) {
    using namespace detail;
    const double R1 = norm(r1), R2 = norm(r2);
    const double dth = transfer_angle(r1, r2);
    if (dth == 0) return 0;
    if (std::fabs(std::sin(dth)) <= 1e-14) return 0;
    const double m = ((M % 2) ? -1.0 : 1.0) * std::sqrt(R1 * R2) * std::cos(dth / 2);
    const double tof = std::sqrt(mu) * tof_in;
    const double rs = R1 + R2;
    int its = 0;
    cd x;
    if (M == 0) {
        const double tp = par_tof(rs, m);
        if (std::fabs(tof - tp) <= atol + rtol * std::fabs(tp)) { x = 0; its = 1; }
        else {
            cd x0; double lo, hi;
            if (tof > tp) {
                const cd tt = tof_eq(cd(dth), rs, m);
                double beta = std::sqrt((tof - tp) / (tt.real() - tp));
                beta *= dth / (2 * M_PI - dth);
                x0 = cd(2 * M_PI * beta / (1 + beta)); lo = 0.0; hi = 2 * M_PI;
            } else if (dth < M_PI) {
                const double tau = rs * rs / (2 * m * m) - 1;
                const cd xtau = cd(0, 1) * std::log(tau + std::sqrt(tau * tau - 1));
                const cd x1 = xtau * std::exp(-2.5);
                const cd tx1 = tof_eq(x1, rs, m);
                const cd tp16 = std::pow(cd(tp), 1.6), tx16 = std::pow(tx1, 1.6);
                const cd ex = 2.5 / (std::log(-tp16) - std::log(tx16 - tp16));
                cd xx = xtau * std::pow(cd(1 - std::pow(tof / tp, 1.6)), ex);
                x0 = cd(0, xx.imag()); lo = 0.0; hi = xtau.imag();
            } else {
                const cd tt = tof_eq(cd(0, dth), rs, m);
                x0 = cd(0, dth * std::sqrt(std::log(tof / tp) / std::log(tt.real() / tp)));
                lo = 0.0; hi = INFINITY;
            }
            x = x0;
            if (!solve_desired(x, tof, rs, m, 0, lo, hi, maxiter, rtol, its)) return 0;
        }
    } else {
        const double tpi = 2 * M_PI, tpr = tpi * M, sq = std::sqrt((double)M);
        const double lo = tpr, hi = tpr + tpi;
        double xm = dth < M_PI ? 2 * std::pow(dth + std::pow(1.0 / 6.0, 2.5 * sq), 0.4) - std::pow(1.0 / 3.0, sq) + tpr
                               : -2 * std::pow(-dth + tpi + std::pow(0.05, sq), 0.4) + (tpi - std::pow(0.25, sq)) + tpr;
        // _solve_minimum_x
        cd xc(xm); bool okm = false; double tolm = 0.01;
        for (int k = 1; k <= maxiter; ++k) {
            cd t, t1, t2, t3; tof_full(xc, rs, m, t, t1, t2, t3);
            const cd step = -2.0 * t1 * t2 / (2.0 * t2 * t2 - t1 * t3);
            const cd xo = xc;
            xc = xc + step;
            if (outside(xc, lo, hi)) xc = xo - t1 / t2;
            const double err = std::abs((xc - xo) / (xc - tpr + 2 * M_PI));
            if ((tof - t.real()) / tof < 1e-4) tolm = 1e-8;
            if (!std::isfinite(err)) break;
            if (err < tolm) { okm = true; its += k; break; }
        }
        if (!okm) return 0;
        xm = xc.real();
        const double tmin = tof_eq(cd(xm), rs, m).real();
        if (tof < tmin - atol) return 0;  // no solution for this M
        if (std::fabs(tof - tmin) <= atol + rtol * std::fabs(tmin)) x = xm;
        else {
            const double xth = dth + tpr;
            const double tth = tof_eq(cd(xth), rs, m).real();
            const double scale = (xm - xth) * (xm - xth) /
                                 (std::fabs(tth - tmin) * (tpr - xth) * (tpr - xth) * (tpr + tpi - xth) * (tpr + tpi - xth));
            const double gm = -std::sqrt((tof - tmin) * scale);
            const int nr = M + 1;
            const double bs = -tpi * (M + nr) * gm + 1, cs = tpi * tpi * M * nr * gm - xm;
            const double xs = (-bs + std::sqrt(bs * bs - 4 * gm * cs)) / (2 * gm);
            const double bl = tpi * (M + nr) * gm + 1, cl = -tpi * tpi * M * nr * gm - xm;
            const double xl = (-bl + std::sqrt(bl * bl + 4 * gm * cl)) / (-2 * gm);
            x = cd(low_path ? xs : xl);
            if (!solve_desired(x, tof, rs, m, M, lo, hi, maxiter, rtol, its)) return 0;
        }
    }
    if (iters) *iters = its;
    const cd u0s = std::cos(x / 2.0);
    const double cdt = std::cos(dth), sdt = std::sin(dth);
    const double p = R1 * R2 * (1 - cdt) / (rs - 2 * m * u0s.real());
    const double d[3] = {r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]};
    const double c = norm(d);
    const double vc = c * std::sqrt(mu * p) / (R1 * R2 * sdt);
    const double vr = std::sqrt(mu / p) * (1 - cdt) / sdt;
    for (int i = 0; i < 3; ++i) {
        v1[i] = vc * d[i] / c + vr * r1[i] / R1;
        v2[i] = vc * d[i] / c - vr * r2[i] / R2;
    }
    return std::isfinite(v1[0] + v2[0]) ? 1 : 0;
}
}  // namespace mcelreath

}  // namespace classic
