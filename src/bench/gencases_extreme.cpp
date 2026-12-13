// Out-of-domain test sets for the generalisation study (docs/generalisation.md). Each set lies
// outside the domain on which a g-lam table was fitted, or outside every other test set.
//   gencases_extreme <set> <n> <seed> <out>
// zero-rev sets (records of 8 doubles {r1, r2, tof, theta}):
//   ultralong   TOF / T_parabolic in [1e12, 1e18]   (rest table fitted for T/T1 <= 1e12)
//   ultrafast   TOF / T_parabolic in [1e-9, 1e-3]   (short table fitted for T/T1 >= 1e-3)
//   ratio       |r2|/|r1| in [1e-6, 1e6], TOF/Tp in [0.1, 100]  (other sets: [0.2, 5])
//   sigma_tiny  sigma = sqrt(c/s) in [1e-6, 0.03], both signs of lambda, |r2| = |r1|
//               (below the zero-rev table; analytic starters), TOF/Tp in [0.1, 100]
// multi-rev sets (records of 9 doubles {r1, r2, tof, theta, M}):
//   mrev_hugeM  M = 10^U(6, 8)  (x_M table sampled to M = 1e7, branch table to 1e6)
//   mrev_edge   M in {1, 3, 30}, x within 10^U(-12, -6) of +-1, i.e. T*/T_min up to ~1e9
//               (branch tables end at v_max; analytic fallback)
//   mrev_tight  M in {1, 3, 30}, x = x_M +- 10^U(-9, -7): closer to the double root than mrev_nearmin
// Geometry otherwise as the main set (random plane with positive z normal, prograde).
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>
#include "cases.hpp"
#include "../../include/glam/glam.hpp"

static void plane(std::mt19937_64& rng, double r2m, double th, double r1[3], double r2[3]) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    const double ph = U(rng) * 2 * M_PI, inc = (U(rng) * 2 - 1) * 1.4, raan = U(rng) * 2 * M_PI;
    const double a[3] = {std::cos(ph), std::sin(ph), 0};
    const double b[3] = {r2m * std::cos(ph + th), r2m * std::sin(ph + th), 0};
    auto rot = [&](const double p[3], double q[3]) {
        const double y1 = p[1] * std::cos(inc), z1 = p[1] * std::sin(inc);
        q[0] = p[0] * std::cos(raan) - y1 * std::sin(raan);
        q[1] = p[0] * std::sin(raan) + y1 * std::cos(raan);
        q[2] = z1;
    };
    rot(a, r1); rot(b, r2);
}

int main(int argc, char** argv) {
    if (argc < 5) { std::fprintf(stderr, "usage: gencases_extreme <set> <n> <seed> <out>\n"); return 1; }
    const std::string set = argv[1];
    const size_t n = std::stoul(argv[2]);
    std::mt19937_64 rng(std::stoull(argv[3]));
    std::uniform_real_distribution<double> U(0.0, 1.0);
    auto lu = [&](double lo, double hi) { return std::pow(10.0, lo + (hi - lo) * U(rng)); };
    const bool mrev = set.rfind("mrev", 0) == 0;
    FILE* f = std::fopen(argv[4], "wb");
    const int64_t nn = (int64_t)n;
    std::fwrite(&nn, 8, 1, f);
    for (size_t i = 0; i < n; ++i) {
        double r1[3], r2[3], tof, th, r2m = std::pow(10.0, std::log10(0.2) + U(rng) * (std::log10(5.0) - std::log10(0.2)));
        th = 1e-2 + U(rng) * (2 * M_PI - 2e-2);
        double M = 0;
        if (set == "ratio") r2m = lu(-6, 6);
        if (set == "sigma_tiny") {
            // |r1| = |r2| = 1: sigma^2 = c/s = 2 sin(th/2) / (1 + sin(th/2)) for th < pi, so pick sigma
            // then solve for th; lambda < 0 via th -> 2 pi - th
            r2m = 1.0;
            const double sg = lu(-6, std::log10(0.03)), s2 = sg * sg;  // chord >= ~1e-12: representable
            const double sh = s2 / (2 - s2);  // sin(th/2)
            th = 2 * std::asin(sh);
            if (U(rng) < 0.5) th = 2 * M_PI - th;
        }
        plane(rng, r2m, th, r1, r2);
        // parabolic time from the cancellation-free T1 (cases.hpp's s^1.5 - (s-c)^1.5 form cancels to 0
        // for tiny transfer angles)
        glam::Geom g0;
        glam::make_geom(r1, r2, 1.0, 1.0, false, g0);
        const double tp = g0.T1 / std::sqrt(2.0 / (g0.s * g0.s * g0.s));
        if (!mrev) {
            double lo = -1, hi = 2;
            if (set == "ultralong") { lo = 12; hi = 18; }
            if (set == "ultrafast") { lo = -9; hi = -3; }
            tof = lu(lo, hi) * tp;
        } else {
            glam::Geom g;
            glam::make_geom(r1, r2, 1.0, 1.0, false, g);
            if (set == "mrev_hugeM") {
                M = std::floor(lu(6, 8));
                const double T00 = std::acos(g.lambda) + g.lambda * g.sigma;
                const double T = (T00 + M * M_PI) * std::exp(std::log(0.95) + U(rng) * (std::log(4.0) - std::log(0.95)));
                tof = T / std::sqrt(2.0 / (g.s * g.s * g.s));
            } else {
                static const int Ms[3] = {1, 3, 30};
                M = Ms[i % 3];
                glam::LamCtx lc{g.lambda, g.l2, g.l3, g.sig2};
                lc.Mpi = M * M_PI;
                double x;
                if (set == "mrev_edge") x = (U(rng) < 0.5 ? -1 : 1) * (1.0 - lu(-12, -6));
                else {
                    // locate x_M accurately (Newton on T' = 0 from the table guess) before offsetting
                    double xm = glam::xm_guess(g.lambda, std::max(g.sigma, 0.03), (int)M);
                    for (int k = 0; k < 50; ++k) {
                        const glam::TD d = glam::tof_derivs(g, lc, xm);
                        const double st = -2.0 * d.DT * d.DDT / (2.0 * d.DDT * d.DDT - d.DT * d.DDDT);
                        xm += st;
                        if (std::fabs(st) < 1e-16) break;
                    }
                    x = xm + (U(rng) < 0.5 ? -1 : 1) * lu(-9, -7);
                }
                const double T = glam::tof(lc, x);
                tof = T / std::sqrt(2.0 / (g.s * g.s * g.s));
            }
        }
        double rec[9] = {r1[0], r1[1], r1[2], r2[0], r2[1], r2[2], tof, th, M};
        std::fwrite(rec, 8, mrev ? 9 : 8, f);
    }
    std::fclose(f);
    return 0;
}
