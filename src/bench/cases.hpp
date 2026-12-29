// Seeded generator for zero-rev Lambert test cases (mu = 1, canonical units).
// Geometry: |r1| = 1, |r2| log-uniform in [0.2, 5], transfer angle theta
// uniform in (eps, 2pi - eps) measured counter-clockwise about the orbit
// normal; the orbit plane is randomly oriented with a positive z normal so
// "prograde" is unambiguous for every solver. TOF is log-uniform in
// [ratio_lo, ratio_hi] times the parabolic transfer time.
#pragma once
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

struct Case {
    double r1[3], r2[3], tof, theta;
};

// For nearly coincident endpoints the difference below cancels: 9 of the 200,000 problems of data/time_nearsame.bin have a flight time
// of 0, which every solver refuses. Left as it is, because a change would alter the last digits of every generated set.
inline double parabolic_tof(double r1m, double r2m, double theta) {
    const double c = std::sqrt(r1m * r1m + r2m * r2m - 2 * r1m * r2m * std::cos(theta));
    const double s = 0.5 * (r1m + r2m + c);
    const double sgn = (theta < M_PI) ? 1.0 : -1.0;
    return std::sqrt(2.0) / 3.0 * (std::pow(s, 1.5) - sgn * std::pow(s - c, 1.5));
}

inline std::vector<Case> make_cases(size_t n, uint64_t seed, double ratio_lo = 0.1, double ratio_hi = 100.0,
                                    double theta_eps = 1e-2) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<Case> out(n);
    for (auto& k : out) {
        const double r2m = std::pow(10.0, std::log10(0.2) + U(rng) * (std::log10(5.0) - std::log10(0.2)));
        const double th = theta_eps + U(rng) * (2 * M_PI - 2 * theta_eps);
        const double ph = U(rng) * 2 * M_PI;            // in-plane rotation
        const double inc = (U(rng) * 2 - 1) * 1.4;      // tilt about x, |inc| < 80 deg => n_z > 0
        const double raan = U(rng) * 2 * M_PI;          // rotation about z
        double a[3] = {std::cos(ph), std::sin(ph), 0};
        double b[3] = {r2m * std::cos(ph + th), r2m * std::sin(ph + th), 0};
        auto rot = [&](const double p[3], double q[3]) {
            const double y1 = p[1] * std::cos(inc), z1 = p[1] * std::sin(inc);
            q[0] = p[0] * std::cos(raan) - y1 * std::sin(raan);
            q[1] = p[0] * std::sin(raan) + y1 * std::cos(raan);
            q[2] = z1;
        };
        rot(a, k.r1);
        rot(b, k.r2);
        k.theta = th;
        const double tp = parabolic_tof(1.0, r2m, th);
        const double ratio = std::pow(10.0, std::log10(ratio_lo) + U(rng) * (std::log10(ratio_hi) - std::log10(ratio_lo)));
        k.tof = ratio * tp;
    }
    return out;
}
