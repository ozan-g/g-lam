// g-lam C++ example: one transfer, every multi-revolution solution, and sensitivities.
// Build with CMake (target example_cpp) or directly:  c++ -std=c++17 -O2 -Iinclude examples/cpp/basic.cpp
#include <glam/lambert.hpp>

#include <cstdio>

int main() {
    // Curtis, Orbital Mechanics for Engineering Students, Example 5.2 (km, s, km^3/s^2)
    const glam::Vec3 r1{5000, 10000, 2100}, r2{-14600, 2500, 7000};
    const double tof = 3600.0, mu = 398600.0;

    const glam::Result s = glam::solve(r1, r2, tof, mu);
    if (!s) {
        std::printf("error: %s\n", glam::to_string(s.status));
        return 1;
    }
    std::printf("v1 = [%.6f %.6f %.6f] km/s\n", s.v1[0], s.v1[1], s.v1[2]);
    std::printf("v2 = [%.6f %.6f %.6f] km/s\n", s.v2[0], s.v2[1], s.v2[2]);

    // Every solution for a 30-hour transfer between the same points
    const double tof2 = 30 * 3600.0;
    std::printf("\nmax revolutions for 30 h: %d\n", glam::max_revolutions(r1, r2, tof2, mu));
    const glam::SolutionSet all = glam::solve_all(r1, r2, tof2, mu, /*max_revs=*/10);
    for (const glam::Result& r : all.solutions)
        std::printf("M = %d %-6s |v1| = %.6f km/s\n", r.revolutions,
                    r.branch == glam::Branch::short_period ? "short" : r.branch == glam::Branch::long_period ? "long" : "",
                    std::sqrt(r.v1[0] * r.v1[0] + r.v1[1] * r.v1[1] + r.v1[2] * r.v1[2]));

    // Exact partial derivatives d(v1, v2)/d(r1, r2, tof), first and second order
    const glam::Sensitivities d = glam::sensitivities(r1, r2, tof, mu, {}, /*order=*/2);
    std::printf("\nd v1x / d tof      = %.6e (km/s)/s\n", d.jacobian[0][6]);
    std::printf("d2 v1x / d tof2    = %.6e (km/s)/s^2\n", d.d2(0, 6, 6));
    return 0;
}
