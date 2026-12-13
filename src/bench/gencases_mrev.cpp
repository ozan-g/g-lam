// Multi-revolution test sets: gencases_mrev <M> <n> <seed> <out>
// Record: 9 doubles {r1[3], r2[3], tof, theta, M}. Geometry as the "main" set;
// non-dimensional T = (T00 + M pi) * r with r log-uniform in [0.95, 4], so a few
// cases near/below the minimum time have no M-rev solution (tests existence logic).
#include <cstdio>
#include <string>
#include "sets.hpp"
int main(int argc, char** argv) {
    if (argc < 5) { std::fprintf(stderr, "usage: gencases_mrev <M> <n> <seed> <out>\n"); return 1; }
    const int M = std::stoi(argv[1]);
    const size_t n = std::stoul(argv[2]);
    auto cs = make_set(all_sets()[0], n, std::stoull(argv[3]));
    std::mt19937_64 rng(std::stoull(argv[3]) ^ 0x9e3779b97f4a7c15ULL);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    FILE* f = std::fopen(argv[4], "wb");
    const int64_t nn = (int64_t)n;
    std::fwrite(&nn, 8, 1, f);
    for (auto& k : cs) {
        const double R1 = std::hypot(k.r1[0], k.r1[1], k.r1[2]), R2 = std::hypot(k.r2[0], k.r2[1], k.r2[2]);
        const double c = std::hypot(k.r2[0] - k.r1[0], k.r2[1] - k.r1[1], k.r2[2] - k.r1[2]);
        const double s = 0.5 * (R1 + R2 + c);
        double lam = std::sqrt(1 - c / s); if (k.theta > M_PI) lam = -lam;
        const double T00 = std::acos(lam) + lam * std::sqrt(1 - lam * lam);
        const double r = std::exp(std::log(0.95) + U(rng) * (std::log(4.0) - std::log(0.95)));
        const double T = (T00 + M * M_PI) * r;
        const double tof = T / std::sqrt(2.0 / (s * s * s));
        double rec[9] = {k.r1[0], k.r1[1], k.r1[2], k.r2[0], k.r2[1], k.r2[2], tof, k.theta, (double)M};
        std::fwrite(rec, 8, 9, f);
    }
    std::fclose(f);
}
