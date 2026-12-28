// Sensitivity benchmark: g-lam vs ivLam2 (first order, and first + second order), plus a
// cross-check that the two codes' derivatives agree. Usage: bench_sens <cases.bin> [reps]
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include "paths.hpp"
#include <cstring>
#include <vector>
#include "cases.hpp"
#include "../../include/glam/lambert.hpp"
extern "C" {
int c_ivlam_init(const char* path, int n);
void c_ivlam_derivs(const double*, const double*, double, int, int, int, double*, double*, double*, double*, int*);
}
static const char* kTree = ivlam_tree_path();
int main(int argc, char** argv) {
    std::freopen(null_device(), "a", stderr);
    c_ivlam_init(kTree, (int)std::strlen(kTree));
    FILE* f = std::fopen(argv[1], "rb"); int64_t n; std::fread(&n, 8, 1, f);
    std::vector<Case> cs(std::min<int64_t>(n, 200000));
    for (auto& k : cs) { double r[8]; std::fread(r, 8, 8, f); std::memcpy(k.r1, r, 24); std::memcpy(k.r2, r + 3, 24); k.tof = r[6]; k.theta = r[7]; }
    const int reps = argc > 2 ? std::atoi(argv[2]) : 3;
    // cross-check
    double worst1 = 0, worst2 = 0; size_t nchk = 0;
    static double d2g[294], dzi[42], d2i[294];
    for (size_t q = 0; q < cs.size(); q += 50) {
        auto& k = cs[q];
        double v1[3], v2[3], dz[6][7], w1[3], w2[3]; int info;
        glam::solve_sens(k.r1, k.r2, k.tof, 1, false, 0, 0, v1, v2, dz, d2g);
        c_ivlam_derivs(k.r1, k.r2, k.tof, k.theta > M_PI ? -1 : 1, 0, 1, w1, w2, dzi, d2i, &info);
        if (info < 0) continue;
        double m1 = 0, e1 = 0, m2 = 0, e2 = 0;
        for (int j = 0; j < 6; ++j) for (int i = 0; i < 7; ++i) {
            m1 = std::max(m1, std::fabs(dz[j][i])); e1 = std::max(e1, std::fabs(dz[j][i] - dzi[j * 7 + i]));
            for (int l = 0; l < 7; ++l) { const double a = d2g[(j * 7 + i) * 7 + l], b = d2i[(j * 7 + l) * 7 + i];
                m2 = std::max(m2, std::fabs(a)); e2 = std::max(e2, std::fabs(a - b)); }
        }
        worst1 = std::max(worst1, e1 / m1); worst2 = std::max(worst2, e2 / m2); ++nchk;
    }
    std::printf("g-lam vs ivLam2 derivatives on %zu cases: max rel. difference 1st %.1e, 2nd %.1e\n", nchk, worst1, worst2);
    double sink = 0;
    auto bench = [&](auto fn) { double best = 1e30; for (int r = 0; r < reps; ++r) { auto t0 = std::chrono::steady_clock::now();
        for (auto& k : cs) sink += fn(k); best = std::min(best, std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size()); } return best; };
    const double tg2 = bench([](const Case& k) { double v1[3], v2[3], dz[6][7]; glam::solve_sens(k.r1, k.r2, k.tof, 1, false, 0, 0, v1, v2, dz, d2g); return dz[0][0]; });
    const double tg1 = bench([](const Case& k) { double v1[3], v2[3], dz[6][7]; glam::solve_sens1(k.r1, k.r2, k.tof, 1, false, 0, 0, v1, v2, dz); return dz[0][0]; });
    const double ti1 = bench([](const Case& k) { double v1[3], v2[3]; int info; c_ivlam_derivs(k.r1, k.r2, k.tof, k.theta > M_PI ? -1 : 1, 0, 0, v1, v2, dzi, d2i, &info); return dzi[0]; });
    const double ti2 = bench([](const Case& k) { double v1[3], v2[3]; int info; c_ivlam_derivs(k.r1, k.r2, k.tof, k.theta > M_PI ? -1 : 1, 0, 1, v1, v2, dzi, d2i, &info); return dzi[0]; });
    const double tp = bench([](const Case& k) { double v1[3], v2[3]; glam::solve(k.r1, k.r2, k.tof, 1.0, glam::Options{}, v1, v2); return v1[0]; });
    std::printf("ns per call   plain solve   + 1st order   + 1st & 2nd order\n");
    std::printf("g-lam        %10.1f   %11.1f   %17.1f\n", tp, tg1, tg2);
    std::printf("ivLam2       %10s   %11.1f   %17.1f\n", "-", ti1, ti2);
    if (sink == 1.234) std::printf("!");
}
