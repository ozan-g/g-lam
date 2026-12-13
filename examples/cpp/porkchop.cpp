// g-lam C++ example: an Earth-Mars porkchop grid (departure C3 and arrival v-infinity).
// Planet positions from JPL's "Approximate Positions of the Planets" (Table 1, mean elements);
// planet velocities by central differences of the positions. Prints the minimum-C3 transfer.
#include <glam/lambert.hpp>

#include <cmath>
#include <cstdio>

namespace {
struct Planet { double a, e, I, L, wbar, node, da, de, dI, dL, dwbar, dnode; };
const Planet kEarth{1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0,
                    0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0};
const Planet kMars{1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891,
                   0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343};
constexpr double kAU = 1.495978707e8;     // km
constexpr double kMuSun = 1.32712440018e11;  // km^3/s^2

glam::Vec3 position(const Planet& p, double jd) {  // heliocentric ecliptic J2000, km
    const double T = (jd - 2451545.0) / 36525.0, d2r = glam::kPi / 180;
    const double a = (p.a + p.da * T) * kAU, e = p.e + p.de * T, I = (p.I + p.dI * T) * d2r;
    const double L = (p.L + p.dL * T) * d2r, wbar = (p.wbar + p.dwbar * T) * d2r, node = (p.node + p.dnode * T) * d2r;
    const double w = wbar - node, M = std::remainder(L - wbar, 2 * glam::kPi);
    double E = M;
    for (int k = 0; k < 30; ++k) E -= (E - e * std::sin(E) - M) / (1 - e * std::cos(E));
    const double xp = a * (std::cos(E) - e), yp = a * std::sqrt(1 - e * e) * std::sin(E);
    const double cw = std::cos(w), sw = std::sin(w), cO = std::cos(node), sO = std::sin(node), ci = std::cos(I), si = std::sin(I);
    return {(cw * cO - sw * sO * ci) * xp + (-sw * cO - cw * sO * ci) * yp,
            (cw * sO + sw * cO * ci) * xp + (-sw * sO + cw * cO * ci) * yp, (sw * si) * xp + (cw * si) * yp};
}
glam::Vec3 velocity(const Planet& p, double jd) {  // km/s
    const glam::Vec3 a = position(p, jd + 0.01), b = position(p, jd - 0.01);
    return {(a[0] - b[0]) / 1728.0, (a[1] - b[1]) / 1728.0, (a[2] - b[2]) / 1728.0};
}
double norm(const glam::Vec3& v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }
}  // namespace

int main() {
    const double jd0 = 2461041.5;  // 2026-01-01
    double best = 1e300, best_dep = 0, best_tof = 0, best_vinf = 0;
    int solved = 0, total = 0;
    for (int i = 0; i < 365; i += 2) {
        const double dep = jd0 + i;
        const glam::Vec3 r1 = position(kEarth, dep), ve = velocity(kEarth, dep);
        for (int days = 100; days <= 450; days += 2) {
            const double arr = dep + days;
            const glam::Vec3 r2 = position(kMars, arr), vm = velocity(kMars, arr);
            ++total;
            const glam::Result s = glam::solve(r1, r2, days * 86400.0, kMuSun);
            if (!s) continue;
            ++solved;
            const double c3 = std::pow(norm({s.v1[0] - ve[0], s.v1[1] - ve[1], s.v1[2] - ve[2]}), 2);
            if (c3 < best) {
                best = c3; best_dep = dep; best_tof = days;
                best_vinf = norm({s.v2[0] - vm[0], s.v2[1] - vm[1], s.v2[2] - vm[2]});
            }
        }
    }
    std::printf("%d of %d grid points solved\n", solved, total);
    std::printf("minimum C3 = %.3f km^2/s^2: departure JD %.1f (%+.0f d from 2026-01-01), %g d flight, arrival v_inf %.3f km/s\n",
                best, best_dep, best_dep - jd0, best_tof, best_vinf);
    return solved == total ? 0 : 1;
}
