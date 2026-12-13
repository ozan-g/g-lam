// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy
// of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// (Full text: LICENSES/MPL-2.0.txt. Benchmark harness only; not part of the g-lam library.)
// Dependency-free, allocation-free port of Izzo's 2015 Lambert algorithm,
// zero-revolution branch, following kep3/src/lambert_problem.cpp line by line
// (same initial guess, same Householder iteration, same tolerances, same
// Battin / Lagrange / Lancaster TOF switching). This exists so the Izzo
// baseline is not penalised by xtensor / std::vector overhead in kep3.
// Original: Copyright (c) Dario Izzo, Francesco Biscani, MPL-2.0.
#pragma once
#include <cmath>

namespace izzo_lean {

struct Ctx { double lambda; };

inline double hypergeometricF(double z, double tol) {
    double Sj = 1.0, Cj = 1.0, err = 1.0, Cj1, Sj1;
    int j = 0;
    while (err > tol) {
        Cj1 = Cj * (3.0 + j) * (1.0 + j) / (2.5 + j) * z / (j + 1);
        Sj1 = Sj + Cj1;
        err = std::fabs(Cj1);
        Sj = Sj1; Cj = Cj1; j = j + 1;
    }
    return Sj;
}

inline double x2tof2(const Ctx& c, double x, unsigned N) {
    const double a = 1.0 / (1.0 - x * x);
    if (a > 0) {
        const double alfa = 2.0 * std::acos(x);
        double beta = 2.0 * std::asin(std::sqrt(c.lambda * c.lambda / a));
        if (c.lambda < 0.0) beta = -beta;
        return (a * std::sqrt(a) * ((alfa - std::sin(alfa)) - (beta - std::sin(beta)) + 2.0 * M_PI * N)) / 2.0;
    } else {
        const double alfa = 2.0 * std::acosh(x);
        double beta = 2.0 * std::asinh(std::sqrt(-c.lambda * c.lambda / a));
        if (c.lambda < 0.0) beta = -beta;
        return (-a * std::sqrt(-a) * ((beta - std::sinh(beta)) - (alfa - std::sinh(alfa))) / 2.0);
    }
}

inline double x2tof(const Ctx& c, double x, unsigned N) {
    const double battin = 0.01, lagrange = 0.2;
    const double dist = std::fabs(x - 1);
    if (dist < lagrange && dist > battin) return x2tof2(c, x, N);
    const double K = c.lambda * c.lambda;
    const double E = x * x - 1.0;
    const double rho = std::fabs(E);
    const double z = std::sqrt(1 + K * E);
    if (dist < battin) {
        const double eta = z - c.lambda * x;
        const double S1 = 0.5 * (1.0 - c.lambda - x * eta);
        double Q = hypergeometricF(S1, 1e-11);
        Q = 4.0 / 3.0 * Q;
        return (eta * eta * eta * Q + 4.0 * c.lambda * eta) / 2.0 + N * M_PI / std::pow(rho, 1.5);
    }
    const double y = std::sqrt(rho);
    const double g = x * z - c.lambda * E;
    double d;
    if (E < 0) { d = N * M_PI + std::acos(g); }
    else { d = std::log(y * (z - c.lambda * x) + g); }
    return (x - c.lambda * z - d / y) / E;
}

inline void dTdx(const Ctx& c, double& DT, double& DDT, double& DDDT, double x, double T) {
    const double l2 = c.lambda * c.lambda, l3 = l2 * c.lambda;
    const double umx2 = 1.0 - x * x;
    const double y = std::sqrt(1.0 - l2 * umx2);
    const double y2 = y * y, y3 = y2 * y;
    DT = 1.0 / umx2 * (3.0 * T * x - 2.0 + 2.0 * l3 * x / y);
    DDT = 1.0 / umx2 * (3.0 * T + 5.0 * x * DT + 2.0 * (1.0 - l2) * l3 / y3);
    DDDT = 1.0 / umx2 * (7.0 * x * DDT + 8.0 * DT - 6.0 * (1.0 - l2) * l2 * l3 * x / y3 / y2);
}

inline unsigned householder(const Ctx& c, double T, double& x0, unsigned N, double eps, unsigned iter_max) {
    unsigned it = 0;
    double err = 1.0, DT, DDT, DDDT;
    while ((err > eps) && (it < iter_max)) {
        const double tof = x2tof(c, x0, N);
        dTdx(c, DT, DDT, DDDT, x0, tof);
        const double delta = tof - T;
        const double DT2 = DT * DT;
        const double xnew = x0 - delta * (DT2 - delta * DDT / 2.0) / (DT * (DT2 - delta * DDT) + DDDT * delta * delta / 6.0);
        err = std::fabs(x0 - xnew);
        x0 = xnew;
        it++;
    }
    return it;
}

// Zero-rev solve. cw=false => prograde (counter-clockwise about +z).
// Returns number of iterations (0 on invalid input).
inline unsigned solve0(const double r0[3], const double r1[3], double tof, double mu, bool cw,
                       double v0[3], double v1[3]) {
    const double cx = r1[0] - r0[0], cy = r1[1] - r0[1], cz = r1[2] - r0[2];
    const double m_c = std::sqrt(cx * cx + cy * cy + cz * cz);
    const double Rs = std::sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
    const double Rf = std::sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    const double m_s = (m_c + Rs + Rf) / 2.0;
    double irs[3] = {r0[0] / Rs, r0[1] / Rs, r0[2] / Rs};
    double irf[3] = {r1[0] / Rf, r1[1] / Rf, r1[2] / Rf};
    double ih[3] = {irs[1] * irf[2] - irs[2] * irf[1], irs[2] * irf[0] - irs[0] * irf[2], irs[0] * irf[1] - irs[1] * irf[0]};
    const double ihn = std::sqrt(ih[0] * ih[0] + ih[1] * ih[1] + ih[2] * ih[2]);
    for (double& q : ih) q /= ihn;
    if (ih[2] == 0) return 0;
    const double lambda2 = 1.0 - m_c / m_s;
    Ctx c{std::sqrt(lambda2)};
    double its[3] = {ih[1] * irs[2] - ih[2] * irs[1], ih[2] * irs[0] - ih[0] * irs[2], ih[0] * irs[1] - ih[1] * irs[0]};
    double itf[3] = {ih[1] * irf[2] - ih[2] * irf[1], ih[2] * irf[0] - ih[0] * irf[2], ih[0] * irf[1] - ih[1] * irf[0]};
    const double nts = std::sqrt(its[0] * its[0] + its[1] * its[1] + its[2] * its[2]);
    const double ntf = std::sqrt(itf[0] * itf[0] + itf[1] * itf[1] + itf[2] * itf[2]);
    for (int j = 0; j < 3; ++j) { its[j] /= nts; itf[j] /= ntf; }
    if (ih[2] < 0.0) { c.lambda = -c.lambda; for (int j = 0; j < 3; ++j) { its[j] = -its[j]; itf[j] = -itf[j]; } }
    if (cw) { c.lambda = -c.lambda; for (int j = 0; j < 3; ++j) { its[j] = -its[j]; itf[j] = -itf[j]; } }
    const double lambda3 = c.lambda * lambda2;
    const double T = std::sqrt(2.0 * mu / m_s / m_s / m_s) * tof;
    const double T00 = std::acos(c.lambda) + c.lambda * std::sqrt(1.0 - lambda2);
    const double T1 = 2.0 / 3.0 * (1.0 - lambda3);
    double x;
    if (T >= T00) x = -(T - T00) / (T - T00 + 4);
    else if (T <= T1) x = T1 * (T1 - T) / (2.0 / 5.0 * (1 - lambda2 * lambda3) * T) + 1;
    else x = std::pow((T / T00), 0.69314718055994529 / std::log(T1 / T00)) - 1.0;
    const unsigned it = householder(c, T, x, 0, 1e-5, 15);
    const double gamma = std::sqrt(mu * m_s / 2.0);
    const double rho = (Rs - Rf) / m_c;
    const double sigma = std::sqrt(1 - rho * rho);
    const double y = std::sqrt(1.0 - lambda2 + lambda2 * x * x);
    const double vrs = gamma * ((c.lambda * y - x) - rho * (c.lambda * y + x)) / Rs;
    const double vrf = -gamma * ((c.lambda * y - x) + rho * (c.lambda * y + x)) / Rf;
    const double vt = gamma * sigma * (y + c.lambda * x);
    const double vts = vt / Rs, vtf = vt / Rf;
    for (int j = 0; j < 3; ++j) { v0[j] = vrs * irs[j] + vts * its[j]; v1[j] = vrf * irf[j] + vtf * itf[j]; }
    return it;
}

// Multi-rev, exactly M >= 1 revolutions, following kep3 lambert_problem.cpp: Halley search for
// the minimum time when T < T00 + M pi (from x = 0, tol 1e-13, <= 12 its), then left and right
// Householder solves (tol 1e-8, <= 15 its) from Izzo's Eq. (31) starters.
// Returns 2 with (left root x < x_M: v0L, v1L, the short-period solution; right: v0R, v1R), or 0 if no M-rev solution.
inline int solveM(const double r0[3], const double r1[3], double tof, double mu, bool cw, unsigned M,
                  double v0L[3], double v1L[3], double v0R[3], double v1R[3]) {
    const double cx = r1[0] - r0[0], cy = r1[1] - r0[1], cz = r1[2] - r0[2];
    const double m_c = std::sqrt(cx * cx + cy * cy + cz * cz);
    const double Rs = std::sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
    const double Rf = std::sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    const double m_s = (m_c + Rs + Rf) / 2.0;
    double irs[3] = {r0[0] / Rs, r0[1] / Rs, r0[2] / Rs};
    double irf[3] = {r1[0] / Rf, r1[1] / Rf, r1[2] / Rf};
    double ih[3] = {irs[1] * irf[2] - irs[2] * irf[1], irs[2] * irf[0] - irs[0] * irf[2], irs[0] * irf[1] - irs[1] * irf[0]};
    const double ihn = std::sqrt(ih[0] * ih[0] + ih[1] * ih[1] + ih[2] * ih[2]);
    for (double& q : ih) q /= ihn;
    if (ih[2] == 0) return 0;
    const double lambda2 = 1.0 - m_c / m_s;
    Ctx c{std::sqrt(lambda2)};
    double its[3] = {ih[1] * irs[2] - ih[2] * irs[1], ih[2] * irs[0] - ih[0] * irs[2], ih[0] * irs[1] - ih[1] * irs[0]};
    double itf[3] = {ih[1] * irf[2] - ih[2] * irf[1], ih[2] * irf[0] - ih[0] * irf[2], ih[0] * irf[1] - ih[1] * irf[0]};
    const double nts = std::sqrt(its[0] * its[0] + its[1] * its[1] + its[2] * its[2]);
    const double ntf = std::sqrt(itf[0] * itf[0] + itf[1] * itf[1] + itf[2] * itf[2]);
    for (int j = 0; j < 3; ++j) { its[j] /= nts; itf[j] /= ntf; }
    if (ih[2] < 0.0) { c.lambda = -c.lambda; for (int j = 0; j < 3; ++j) { its[j] = -its[j]; itf[j] = -itf[j]; } }
    if (cw) { c.lambda = -c.lambda; for (int j = 0; j < 3; ++j) { its[j] = -its[j]; itf[j] = -itf[j]; } }
    const double T = std::sqrt(2.0 * mu / m_s / m_s / m_s) * tof;
    const double T00 = std::acos(c.lambda) + c.lambda * std::sqrt(1.0 - lambda2);
    const double T0 = T00 + M * M_PI;
    if (T < T0) {  // Halley iterations for the minimum time
        int it = 0;
        double T_min = T0, x_old = 0.0, x_new = 0.0, DT, DDT, DDDT;
        while (true) {
            dTdx(c, DT, DDT, DDDT, x_old, T_min);
            if (DT != 0.0) x_new = x_old - DT * DDT / (DDT * DDT - DT * DDDT / 2.0);
            const double err = std::fabs(x_old - x_new);
            if ((err < 1e-13) || (it > 12)) break;
            T_min = x2tof(c, x_new, M);
            x_old = x_new;
            it++;
        }
        if (T_min > T) return 0;
    }
    double x[2];
    double tmp = std::pow((M * M_PI + M_PI) / (8.0 * T), 2.0 / 3.0);
    x[0] = (tmp - 1) / (tmp + 1);
    householder(c, T, x[0], M, 1e-8, 15);
    tmp = std::pow((8.0 * T) / (M * M_PI), 2.0 / 3.0);
    x[1] = (tmp - 1) / (tmp + 1);
    householder(c, T, x[1], M, 1e-8, 15);
    const double gamma = std::sqrt(mu * m_s / 2.0);
    const double rho = (Rs - Rf) / m_c;
    const double sigma = std::sqrt(1 - rho * rho);
    double* out0[2] = {v0L, v0R};
    double* out1[2] = {v1L, v1R};
    for (int i = 0; i < 2; ++i) {
        const double y = std::sqrt(1.0 - lambda2 + lambda2 * x[i] * x[i]);
        const double vrs = gamma * ((c.lambda * y - x[i]) - rho * (c.lambda * y + x[i])) / Rs;
        const double vrf = -gamma * ((c.lambda * y - x[i]) + rho * (c.lambda * y + x[i])) / Rf;
        const double vt = gamma * sigma * (y + c.lambda * x[i]);
        for (int j = 0; j < 3; ++j) { out0[i][j] = vrs * irs[j] + vt / Rs * its[j]; out1[i][j] = vrf * irf[j] + vt / Rf * itf[j]; }
    }
    return 2;
}

} // namespace izzo_lean
