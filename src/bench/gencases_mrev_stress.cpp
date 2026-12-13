// Multi-rev stress sets: gencases_mrev_stress <mode> <M> <n> <seed> <out>
// modes: nearmin  - T* just above the minimum time (branches nearly merge), via x = x_M(approx) +- 10^[-7,-2]
//        far      - very long T*, x within 10^[-6,-1] of +-1 (beyond the branch tables)
//        nearsame - nearly coincident endpoints (lambda -> +-1) with random x on (-0.99, 0.99)
// T* is produced from a chosen x with the time-of-flight formula; the reference re-solves independently.
#include <cstdio>
#include <string>
#include "sets.hpp"
#include "../../include/glam/glam.hpp"
int main(int argc, char** argv) {
    const std::string mode = argv[1];
    const int M = std::stoi(argv[2]);
    const size_t n = std::stoul(argv[3]);
    const uint64_t seed = std::stoull(argv[4]);
    const SetSpec& base = mode == "nearsame" ? all_sets()[7] : all_sets()[0];
    auto cs = make_set(base, n, seed);
    std::mt19937_64 rng(seed * 7 + 1);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    FILE* f = std::fopen(argv[5], "wb");
    const int64_t nn = (int64_t)n;
    std::fwrite(&nn, 8, 1, f);
    for (auto& k : cs) {
        glam::Geom g;
        glam::make_geom(k.r1, k.r2, 1.0, 1.0, false, g);
        glam::LamCtx lc{g.lambda, g.l2, g.l3, g.sig2};
        lc.Mpi = M * M_PI;
        double x;
        if (mode == "nearmin") {
            const double xm = glam::xm_guess(g.lambda, g.sigma, M);
            x = xm + (U(rng) < 0.5 ? -1 : 1) * std::pow(10.0, -7.0 + 5.0 * U(rng));
        } else if (mode == "far") {
            x = (U(rng) < 0.5 ? -1 : 1) * (1.0 - std::pow(10.0, -6.0 + 5.0 * U(rng)));
        } else {
            x = -0.99 + 1.98 * U(rng);
        }
        const double T = glam::tof(lc, x);
        const double tof = T / std::sqrt(2.0 / (g.s * g.s * g.s));
        double rec[9] = {k.r1[0], k.r1[1], k.r1[2], k.r2[0], k.r2[1], k.r2[2], tof, k.theta, (double)M};
        std::fwrite(rec, 8, 9, f);
    }
    std::fclose(f);
}
