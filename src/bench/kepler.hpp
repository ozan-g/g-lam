// Independent two-body propagator (universal variables) used ONLY to check
// solver accuracy: propagate (r1, v1) for tof and compare against r2.
// Root-solve is safeguarded Newton on a monotone function (dF/dchi = r > 0),
// so it cannot diverge.
#pragma once
#include <cmath>

namespace kepler {

inline void stumpff(double z, double& C, double& S) {
    if (z > 1e-3) {
        const double s = std::sqrt(z);
        C = (1.0 - std::cos(s)) / z;
        S = (s - std::sin(s)) / (s * z);
    } else if (z < -1e-3) {
        const double s = std::sqrt(-z);
        C = (std::cosh(s) - 1.0) / (-z);
        S = (std::sinh(s) - s) / (s * (-z));
    } else {  // series
        C = 1.0 / 2 - z / 24 + z * z / 720 - z * z * z / 40320 + z * z * z * z / 3628800;
        S = 1.0 / 6 - z / 120 + z * z / 5040 - z * z * z / 362880 + z * z * z * z / 39916800;
    }
}

// mu = 1. Returns false if the root solve failed.
inline bool propagate(const double r0[3], const double v0[3], double dt, double r[3], double v[3]) {
    const double r0m = std::sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
    const double v2 = v0[0] * v0[0] + v0[1] * v0[1] + v0[2] * v0[2];
    const double rv = r0[0] * v0[0] + r0[1] * v0[1] + r0[2] * v0[2];
    const double alpha = 2.0 / r0m - v2;
    auto F = [&](double chi, double& dF) {
        double C, S;
        const double z = alpha * chi * chi;
        stumpff(z, C, S);
        const double chi2 = chi * chi;
        dF = rv * chi * (1.0 - z * S) + (1.0 - alpha * r0m) * chi2 * C + r0m;  // = r(chi)
        return rv * chi2 * C + (1.0 - alpha * r0m) * chi2 * chi * S + r0m * chi - dt;
    };
    // bracket: F(0) = -dt < 0, F increasing
    double lo = 0.0, hi = (alpha > 0 ? alpha * dt : dt / r0m);
    if (hi <= 0) hi = 1.0;
    double dF;
    int guard = 0;
    while (F(hi, dF) < 0.0) { lo = hi; hi *= 2.0; if (++guard > 200) return false; }
    double chi = 0.5 * (lo + hi);
    for (int it = 0; it < 200; ++it) {
        const double f = F(chi, dF);
        if (f < 0) lo = chi; else hi = chi;
        double nx = chi - f / dF;
        if (!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
        if (std::fabs(nx - chi) <= 1e-16 * std::fabs(nx) || hi - lo <= 4e-16 * std::fabs(hi)) { chi = nx; break; }
        chi = nx;
    }
    double C, S;
    const double z = alpha * chi * chi;
    stumpff(z, C, S);
    const double chi2 = chi * chi;
    const double f = 1.0 - chi2 / r0m * C;
    const double g = dt - chi2 * chi * S;
    for (int j = 0; j < 3; ++j) r[j] = f * r0[j] + g * v0[j];
    const double rm = std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    const double fd = chi / (rm * r0m) * (z * S - 1.0);
    const double gd = 1.0 - chi2 / rm * C;
    for (int j = 0; j < 3; ++j) v[j] = fd * r0[j] + gd * v0[j];
    return true;
}

}  // namespace kepler
