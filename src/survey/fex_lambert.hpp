// SPDX-License-Identifier: BSD-2-Clause
// Licence: LICENSES/BSD-2-Clause_FEX-Lambert.txt (also reproduced below). Benchmark harness only.
// Line-by-line C++ port of Rody Oldenhuis' lambert.m (MATLAB File Exchange #26348, GitHub
// rodyo/FEX-Lambert, BSD-2-Clause, Copyright (c) 2018 Rody Oldenhuis): Izzo's 2006 MGA.M solver
// (log / tan transformed secant iteration) with fallback to Lancaster-Blanchard-Gooding Halley.
// Benchmark-only port for the 2026-11-27 survey. Differences from the original: the time unit is
// the caller's (the original multiplies tf by 86400), and the optional extremal-distance output
// (minmax_distances) is not computed. Conventions as in the original: tf < 0 selects the long way,
// m < 0 the left multi-revolution branch.
//
// Original licence (BSD-2-Clause), reproduced as condition 1 requires:
//   Copyright (c) 2018, Rody Oldenhuis
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are met:
//
//   1. Redistributions of source code must retain the above copyright notice, this
//      list of conditions and the following disclaimer.
//   2. Redistributions in binary form must reproduce the above copyright notice,
//      this list of conditions and the following disclaimer in the documentation
//      and/or other materials provided with the distribution.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
//   ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
//   WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
//   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
//   ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
//   (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
//   LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
//   ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
//   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
//   The views and conclusions contained in the software and documentation are those
//   of the authors and should not be interpreted as representing official policies,
//   either expressed or implied, of this project.
#pragma once
#include <algorithm>
#include <cmath>

namespace fex_lambert {
namespace detail {
inline double sgn(double v) { return (v > 0) - (v < 0); }
inline void cross(const double a[3], const double b[3], double c[3]) {
    c[0] = a[1] * b[2] - a[2] * b[1]; c[1] = a[2] * b[0] - a[0] * b[2]; c[2] = a[0] * b[1] - a[1] * b[0];
}
inline double dot(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

inline void sigmax(double y, double& sig, double& d1, double& d2, double& d3) {
    static const double an[25] = {
        4.000000000000000e-001, 2.142857142857143e-001, 4.629629629629630e-002,
        6.628787878787879e-003, 7.211538461538461e-004, 6.365740740740740e-005,
        4.741479925303455e-006, 3.059406328320802e-007, 1.742836409255060e-008,
        8.892477331109578e-010, 4.110111531986532e-011, 1.736709384841458e-012,
        6.759767240041426e-014, 2.439123386614026e-015, 8.203411614538007e-017,
        2.583771576869575e-018, 7.652331327976716e-020, 2.138860629743989e-021,
        5.659959451165552e-023, 1.422104833817366e-024, 3.401398483272306e-026,
        7.762544304774155e-028, 1.693916882090479e-029, 3.541295006766860e-031,
        7.105336187804402e-033};
    double pw[26]; pw[0] = 1; for (int k = 1; k <= 25; ++k) pw[k] = pw[k - 1] * y;  // pw[k] = y^k
    sig = 4.0 / 3.0; d1 = d2 = d3 = 0;
    for (int k = 1; k <= 25; ++k) {           // MATLAB index k (1-based)
        const double a = an[k - 1];
        sig += pw[k] * a;
        d1 += k * pw[k - 1] * a;               // [1, powers(1:24)](k) = y^(k-1)
        d2 += k * (k - 1) * (k == 1 ? 1.0 / y : pw[k - 2]) * a;      // [1/y, 1, powers(1:23)](k) = y^(k-2)
        d3 += k * (k - 1) * (k - 2.0) * (k == 1 ? 1.0 / (y * y) : k == 2 ? 1.0 / y : pw[k - 3]) * a;
    }
}

inline void lb_T(double x, double q, int m, double& T, double& Tp, double& Tpp, double& Tppp) {
    if (x < -1) x = std::fabs(x) - 2;
    else if (x == -1) x = x + 2.220446049250313e-16;
    const double E = x * x - 1;
    if (x == 1) {
        T = 4.0 / 3.0 * (1 - q * q * q);
        Tp = 4.0 / 5.0 * (std::pow(q, 5) - 1);
        Tpp = Tp + 120.0 / 70.0 * (1 - std::pow(q, 7));
        Tppp = 3 * (Tpp - Tp) + 2400.0 / 1080.0 * (std::pow(q, 9) - 1);
    } else if (std::fabs(x - 1) < 1e-2) {
        double s1, a1, b1, c1, s2, a2, b2, c2;
        sigmax(-E, s1, a1, b1, c1); sigmax(-E * q * q, s2, a2, b2, c2);
        T = s1 - q * q * q * s2;
        Tp = 2 * x * (std::pow(q, 5) * a2 - a1);
        Tpp = Tp / x + 4 * x * x * (b1 - std::pow(q, 7) * b2);
        Tppp = 3 * (Tpp - Tp / x) / x + 8 * x * x * (std::pow(q, 9) * c2 - c1);
    } else {
        const double y = std::sqrt(std::fabs(E)), z = std::sqrt(1 + q * q * E);
        const double f = y * (z - q * x), g = x * z - q * E;
        double d;
        if (E < 0) d = std::atan2(f, g) + M_PI * m;
        else if (E == 0) d = 0;
        else d = std::log(std::max(0.0, f + g));
        const double q3 = q * q * q;
        T = 2 * (x - q * z - d / y) / E;
        Tp = (4 - 4 * q3 * x / z - 3 * x * T) / E;
        Tpp = (-4 * q3 / z * (1 - q * q * x * x / (z * z)) - 3 * T - 3 * x * Tp) / E;
        Tppp = (4 * q3 / (z * z) * ((1 - q * q * x * x / (z * z)) + 2 * q * q * x / (z * z) * (z - x)) - 8 * Tp - 7 * x * Tpp) / E;
    }
}

// lambert_LancasterBlanchard: returns 1 on success.
inline int lancaster_blanchard(const double r1vec[3], const double r2vec[3], double tf, int m, double muC, double V1[3], double V2[3]) {
    const double tol = 1e-12;
    const double r1 = std::sqrt(dot(r1vec, r1vec)), r2 = std::sqrt(dot(r2vec, r2vec));
    double r1u[3], r2u[3], cp[3], cpu[3], th1[3], th2[3];
    for (int j = 0; j < 3; ++j) { r1u[j] = r1vec[j] / r1; r2u[j] = r2vec[j] / r2; }
    cross(r1vec, r2vec, cp);
    const double mcp = std::sqrt(dot(cp, cp));
    for (int j = 0; j < 3; ++j) cpu[j] = cp[j] / mcp;
    cross(cpu, r1u, th1); cross(cpu, r2u, th2);
    double dth = std::acos(std::max(-1.0, std::min(1.0, dot(r1vec, r2vec) / r1 / r2)));
    const double longway = sgn(tf); tf = std::fabs(tf);
    if (longway < 0) dth = dth - 2 * M_PI;
    const double leftbranch = sgn(m); m = std::abs(m);
    const double c = std::sqrt(r1 * r1 + r2 * r2 - 2 * r1 * r2 * std::cos(dth));
    const double s = (r1 + r2 + c) / 2;
    const double T = std::sqrt(8 * muC / (s * s * s)) * tf;
    const double q = std::sqrt(r1 * r2) / s * std::cos(dth / 2);
    double T0, Tp, Tpp, Tppp, dummy;
    lb_T(0, q, m, T0, Tp, Tpp, Tppp);
    const double Td = T0 - T;
    const double phr = std::fmod(2 * std::atan2(1 - q * q, 2 * q) + 2 * M_PI, 2 * M_PI);  // MATLAB mod(.,2pi)
    double x0;
    if (m == 0) {
        double x01 = T0 * Td / 4 / T;
        if (Td > 0) x0 = x01;
        else {
            x01 = Td / (4 - Td);
            const double x02 = -std::sqrt(-Td / (T + T0 / 2));
            const double W = x01 + 1.7 * std::sqrt(2 - phr / M_PI);
            const double x03 = W >= 0 ? x01 : x01 + std::pow(-W, 1.0 / 16) * (x02 - x01);
            const double lambda = 1 + x03 * (1 + x01) / 2 - 0.03 * x03 * x03 * std::sqrt(1 + x01);
            x0 = lambda * x03;
        }
        if (x0 < -1) return 0;
    } else {
        const double xMpi = 4 / (3 * M_PI * (2 * m + 1));
        double xM0;
        if (phr < M_PI) xM0 = xMpi * std::pow(phr / M_PI, 1.0 / 8);
        else if (phr > M_PI) xM0 = xMpi * (2 - std::pow(2 - phr / M_PI, 1.0 / 8));
        else xM0 = 0;
        double xM = xM0; Tp = INFINITY; int it = 0;
        while (std::fabs(Tp) > tol) {
            ++it;
            lb_T(xM, q, m, dummy, Tp, Tpp, Tppp);
            const double xMp = xM;
            xM = xM - 2 * Tp * Tpp / (2 * Tpp * Tpp - Tp * Tppp);
            if (it % 7) xM = (xMp + xM) / 2;
            if (it > 25) return 0;
        }
        if (xM < -1 || xM > 1) return 0;
        double TM; lb_T(xM, q, m, TM, Tp, Tpp, Tppp);
        if (TM > T) return 0;
        const double TmTM = T - TM, T0mTM = T0 - TM;
        lb_T(xM, q, m, dummy, Tp, Tpp, Tppp);
        if (leftbranch > 0) {
            const double x = std::sqrt(TmTM / (Tpp / 2 + TmTM / ((1 - xM) * (1 - xM))));
            double W = xM + x;
            W = 4 * W / (4 + TmTM) + (1 - W) * (1 - W);
            x0 = x * (1 - (1 + m + (dth - 0.5)) / (1 + 0.15 * m) * x * (W / 2 + 0.03 * x * std::sqrt(W))) + xM;
            if (x0 > 1) return 0;
        } else {
            if (Td > 0) x0 = xM - std::sqrt(TM / (Tpp / 2 - TmTM * (Tpp / 2 / T0mTM - 1 / (xM * xM))));
            else {
                const double x00 = Td / (4 - Td);
                double W = x00 + 1.7 * std::sqrt(2 * (1 - phr));
                const double x03 = W >= 0 ? x00 : x00 - std::sqrt(std::pow(-W, 1.0 / 8)) * (x00 + std::sqrt(-Td / (1.5 * T0 - Td)));
                W = 4 / (4 - Td);
                const double lambda = (1 + (1 + m + 0.24 * (dth - 0.5)) / (1 + 0.15 * m) * x03 * (W / 2 - 0.03 * x03 * std::sqrt(W)));
                x0 = x03 * lambda;
            }
            if (x0 < -1) return 0;
        }
    }
    double x = x0, Tx = INFINITY; int it = 0;
    while (std::fabs(Tx) > tol) {
        ++it;
        lb_T(x, q, m, Tx, Tp, Tpp, Tppp);
        Tx = Tx - T;
        const double xp = x;
        x = x - 2 * Tx * Tp / (2 * Tp * Tp - Tx * Tpp);
        if (it % 7) x = (xp + x) / 2;
        if (it > 25) return 0;
    }
    const double gamma = std::sqrt(muC * s / 2);
    double sigma, rho, z;
    if (c == 0) { sigma = 1; rho = 0; z = std::fabs(x); }
    else { sigma = 2 * std::sqrt(r1 * r2 / (c * c)) * std::sin(dth / 2); rho = (r1 - r2) / c; z = std::sqrt(1 + q * q * (x * x - 1)); }
    const double Vr1 = +gamma * ((q * z - x) - rho * (q * z + x)) / r1;
    const double Vr2 = -gamma * ((q * z - x) + rho * (q * z + x)) / r2;
    const double Vt1 = sigma * gamma * (z + q * x) / r1, Vt2 = sigma * gamma * (z + q * x) / r2;
    for (int j = 0; j < 3; ++j) { V1[j] = Vt1 * th1[j] + Vr1 * r1u[j]; V2[j] = Vt2 * th2[j] + Vr2 * r2u[j]; }
    return 1;
}
}  // namespace detail

// lambert(): Izzo's MGA.M stage, falling back to Lancaster-Blanchard. Returns 1 on success.
inline int solve(const double r1vec_in[3], const double r2vec_in[3], double tf, int m, double muC, double V1[3], double V2[3]) {
    using namespace detail;
    const double tol = 1e-14; bool bad = false;
    const double r1 = std::sqrt(dot(r1vec_in, r1vec_in));
    double r1vec[3], r2vec[3];
    for (int j = 0; j < 3; ++j) { r1vec[j] = r1vec_in[j] / r1; r2vec[j] = r2vec_in[j] / r1; }
    const double V = std::sqrt(muC / r1), Tu = r1 / V;
    tf = tf / Tu;
    const double mr2 = std::sqrt(dot(r2vec, r2vec));
    double dth = std::acos(std::max(-1.0, std::min(1.0, dot(r1vec, r2vec) / mr2)));
    const double leftbranch = sgn(m), longway = sgn(tf);
    m = std::abs(m); tf = std::fabs(tf);
    if (longway < 0) dth = 2 * M_PI - dth;
    const double c = std::sqrt(1 + mr2 * mr2 - 2 * mr2 * std::cos(dth));
    const double s = (1 + mr2 + c) / 2, a_min = s / 2;
    const double Lambda = std::sqrt(mr2) * std::cos(dth / 2) / s;
    double cp[3]; cross(r1vec, r2vec, cp);
    const double mcr = std::sqrt(dot(cp, cp));
    double nrm[3] = {cp[0] / mcr, cp[1] / mcr, cp[2] / mcr};
    const double logt = std::log(tf);
    double inn1, inn2, x1, x2;
    if (m == 0) { inn1 = -0.5233; inn2 = +0.5233; x1 = std::log(1 + inn1); x2 = std::log(1 + inn2); }
    else {
        if (leftbranch < 0) { inn1 = -0.5234; inn2 = -0.2234; } else { inn1 = +0.7234; inn2 = +0.5234; }
        x1 = std::tan(inn1 * M_PI / 2); x2 = std::tan(inn2 * M_PI / 2);
    }
    auto y12 = [&](double xx) {
        const double aa = a_min / (1 - xx * xx);
        const double bb = longway * 2 * std::asin(std::sqrt((s - c) / 2 / aa));
        const double al = 2 * std::acos(std::max(-1.0, std::min(1.0, xx)));
        return aa * std::sqrt(aa) * ((al - std::sin(al)) - (bb - std::sin(bb)) + 2 * M_PI * m);
    };
    double y1, y2;
    if (m == 0) { y1 = std::log(y12(inn1)) - logt; y2 = std::log(y12(inn2)) - logt; }
    else { y1 = y12(inn1) - tf; y2 = y12(inn2) - tf; }
    double err = INFINITY, xnew = 0; int it = 0;
    while (err > tol) {
        ++it;
        xnew = (x1 * y2 - y1 * x2) / (y2 - y1);
        const double x = m == 0 ? std::exp(xnew) - 1 : std::atan(xnew) * 2 / M_PI;
        const double a = a_min / (1 - x * x);
        double alfa, beta;
        if (x < 1) { beta = longway * 2 * std::asin(std::sqrt((s - c) / 2 / a)); alfa = 2 * std::acos(std::max(-1.0, std::min(1.0, x))); }
        else { alfa = 2 * std::acosh(x); beta = longway * 2 * std::asinh(std::sqrt((s - c) / (-2 * a))); }
        double tof;
        if (a > 0) tof = a * std::sqrt(a) * ((alfa - std::sin(alfa)) - (beta - std::sin(beta)) + 2 * M_PI * m);
        else tof = -a * std::sqrt(-a) * ((std::sinh(alfa) - alfa) - (std::sinh(beta) - beta));
        const double ynew = m == 0 ? std::log(tof) - logt : tof - tf;
        x1 = x2; x2 = xnew; y1 = y2; y2 = ynew;
        err = std::fabs(x1 - xnew);
        if (it > 15) { bad = true; break; }
    }
    if (bad) {   // NOTE: un-normalized quantities, as in the original
        double a[3], b[3];
        for (int j = 0; j < 3; ++j) { a[j] = r1vec[j] * r1; b[j] = r2vec[j] * r1; }
        return lancaster_blanchard(a, b, longway * tf * Tu, (int)leftbranch * m, muC, V1, V2);
    }
    const double x = m == 0 ? std::exp(xnew) - 1 : std::atan(xnew) * 2 / M_PI;
    const double a = a_min / (1 - x * x);
    double eta2;
    if (x < 1) {
        const double beta = longway * 2 * std::asin(std::sqrt((s - c) / 2 / a));
        const double alfa = 2 * std::acos(std::max(-1.0, std::min(1.0, x)));
        const double psi = (alfa - beta) / 2; eta2 = 2 * a * std::sin(psi) * std::sin(psi) / s;
    } else {
        const double beta = longway * 2 * std::asinh(std::sqrt((c - s) / 2 / a));
        const double alfa = 2 * std::acosh(x);
        const double psi = (alfa - beta) / 2; eta2 = -2 * a * std::sinh(psi) * std::sinh(psi) / s;
    }
    const double eta = std::sqrt(eta2);
    const double ih[3] = {longway * nrm[0], longway * nrm[1], longway * nrm[2]};
    const double r2n[3] = {r2vec[0] / mr2, r2vec[1] / mr2, r2vec[2] / mr2};
    double c1[3], c2[3]; cross(ih, r1vec, c1); cross(ih, r2n, c2);
    const double Vr1 = 1 / eta / std::sqrt(a_min) * (2 * Lambda * a_min - Lambda - x * eta);
    const double sh = std::sin(dth / 2);
    const double Vt1 = std::sqrt(mr2 / a_min / eta2 * sh * sh);
    const double Vt2 = Vt1 / mr2;
    const double Vr2 = (Vt1 - Vt2) / std::tan(dth / 2) - Vr1;
    for (int j = 0; j < 3; ++j) { V1[j] = (Vr1 * r1vec[j] + Vt1 * c1[j]) * V; V2[j] = (Vr2 * r2n[j] + Vt2 * c2[j]) * V; }
    return std::isfinite(V1[0] + V1[1] + V1[2] + V2[0] + V2[1] + V2[2]);
}
}  // namespace fex_lambert
