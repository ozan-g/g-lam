// Named test sets. Each maps to generator parameters in cases.hpp.
#pragma once
#include <string>
#include <vector>
#include "cases.hpp"

struct SetSpec {
    const char* name;
    double ratio_lo, ratio_hi;  // TOF / parabolic TOF
    double theta_lo, theta_hi;  // transfer-angle window (rad), sampled uniformly
};

// theta window: uniform in [theta_lo, theta_hi]
inline const std::vector<SetSpec>& all_sets() {
    static const std::vector<SetSpec> s = {
        {"main",        0.1,   100.0,  1e-2,            2 * M_PI - 1e-2},  // typical mission-design range
        {"hyperbolic",  1e-3,  0.999,  1e-2,            2 * M_PI - 1e-2},  // fast, hyperbolic transfers
        {"nearpara",    0.99,  1.01,   1e-2,            2 * M_PI - 1e-2},  // near-parabolic
        {"longtof",     100.0, 1e6,    1e-2,            2 * M_PI - 1e-2},  // very long zero-rev TOF
        {"near180",     0.1,   100.0,  M_PI - 1e-2,     M_PI + 1e-2},      // near half-revolution
        {"near0",       0.1,   100.0,  1e-6,            1e-2},             // nearly collinear, short way
        {"near360",     0.1,   100.0,  2 * M_PI - 1e-2, 2 * M_PI - 1e-6},  // nearly a full revolution
        {"nearsame",    0.1,   100.0,  0.0,             0.0},              // nearly coincident endpoints (lambda -> +-1), special-cased below
    };
    return s;
}

inline std::vector<Case> make_set(const SetSpec& sp, size_t n, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<Case> out(n);
    const bool nearsame = std::string(sp.name) == "nearsame";
    for (auto& k : out) {
        double r2m = std::pow(10.0, std::log10(0.2) + U(rng) * (std::log10(5.0) - std::log10(0.2)));
        double th = sp.theta_lo + U(rng) * (sp.theta_hi - sp.theta_lo);
        if (nearsame) {  // |r2| = 1 +- 10^[-8,-2], angle 10^[-8,-2] from 0 or from 2 pi
            r2m = 1.0 + (U(rng) < 0.5 ? -1 : 1) * std::pow(10.0, -8.0 + 6.0 * U(rng));
            const double a = std::pow(10.0, -8.0 + 6.0 * U(rng));
            th = (U(rng) < 0.5) ? a : 2 * M_PI - a;
        }
        const double ph = U(rng) * 2 * M_PI, inc = (U(rng) * 2 - 1) * 1.4, raan = U(rng) * 2 * M_PI;
        const double a[3] = {std::cos(ph), std::sin(ph), 0};
        const double b[3] = {r2m * std::cos(ph + th), r2m * std::sin(ph + th), 0};
        auto rot = [&](const double p[3], double q[3]) {
            const double y1 = p[1] * std::cos(inc), z1 = p[1] * std::sin(inc);
            q[0] = p[0] * std::cos(raan) - y1 * std::sin(raan);
            q[1] = p[0] * std::sin(raan) + y1 * std::cos(raan);
            q[2] = z1;
        };
        rot(a, k.r1); rot(b, k.r2);
        k.theta = th;
        const double ratio = std::pow(10.0, std::log10(sp.ratio_lo) + U(rng) * (std::log10(sp.ratio_hi) - std::log10(sp.ratio_lo)));
        k.tof = ratio * parabolic_tof(1.0, r2m, th);
    }
    return out;
}
