// SPDX-License-Identifier: BSD-3-Clause
// Licence and notice: LICENSES/BSD-3-Clause_Fortran-Astrodynamics-Toolkit.txt. Verification tool only.
// Faithful C++ port of R. H. Gooding's TLAMB (1990), time-of-flight evaluation only
// (n = 0 path), from the Fortran Astrodynamics Toolkit's lambert_module.f90
// (Jacob Williams, BSD-3). Used only to compare time-of-flight formulations.
// Gooding's normalisation: t_G = 2 T (Izzo's T); q = lambda; qsqfm1 = 1 - lambda^2 = c/s.
#pragma once
#include <cmath>

namespace gooding_port {

inline double tlamb(int m, double q, double qsqfm1, double x) {
    const double sw = 0.4;
    const double qsq = q * q, xsq = x * x;
    const double u = (1.0 - x) * (1.0 + x);
    double t;
    if (m > 0 || x < 0.0 || std::fabs(u) > sw) {  // direct computation
        const double y = std::sqrt(std::fabs(u));
        const double z = std::sqrt(qsqfm1 + qsq * xsq);
        const double qx = q * x;
        double a = 0, b = 0, aa = 0, bb = 0;
        if (qx <= 0.0) { a = z - qx; b = q * z - x; }
        if (qx > 0.0) { aa = z + qx; bb = q * z + x; a = qsqfm1 / aa; b = qsqfm1 * (qsq * u - xsq) / bb; }
        const double g = (qx * u >= 0.0) ? x * z + q * u : (xsq - qsq * u) / (x * z - q * u);
        const double f = a * y;
        if (x <= 1.0) {
            t = m * M_PI + std::atan2(f, g);
        } else if (f > sw) {
            t = std::log(f + g);
        } else {
            const double fg1 = f / (g + 1.0);
            double term = 2.0 * fg1;
            const double fg1sq = fg1 * fg1;
            t = term;
            double twoi1 = 1.0, told;
            do { twoi1 += 2.0; term *= fg1sq; told = t; t = t + term / twoi1; } while (t != told);
        }
        t = 2.0 * (t / y + b) / u;
    } else {  // series
        double u0i = 1.0, term = 4.0, tq = q * qsqfm1, tqsum;
        int i = 0;
        tqsum = (q < 0.5) ? 1.0 - q * qsq : (1.0 / (1.0 + q) + q) * qsqfm1;
        double ttmold = term / 3.0;
        t = ttmold * tqsum;
        double told;
        do {
            i = i + 1;
            const double p = i;
            u0i = u0i * u;
            term = term * (p - 0.5) / p;
            tq = tq * qsq;
            tqsum = tqsum + tq;
            told = t;
            const double tterm = term / (2.0 * p + 3.0);
            const double tqterm = tterm * tqsum;
            t = t - u0i * ((1.5 * p + 0.25) * tqterm / (p * p - 0.25) - ttmold * tq);
            ttmold = tterm;
        } while (t != told);
        t = t / xsq;  // as in the original (series branch ends with t = t/xsq)
    }
    return t;
}

}  // namespace gooding_port
