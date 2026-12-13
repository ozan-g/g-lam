// Zero-rev comparison including ivLam v1.06 (hi-res ID#7 coefficients, default 1 fixed 3rd-order step).
//   bench_ivlam1 acc <cases> <ref> | bench_ivlam1 time <cases> [reps]
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include "paths.hpp"
#include <cstring>
#include <string>
#include <vector>
#include "cases.hpp"
#include "../baselines/izzo_lean.hpp"
#include "../baselines/gooding_full.hpp"
#include "../../include/glam/glam.hpp"
extern "C" {
int c_ivlam1_init(const char*, int);
void c_ivlam1_zerorev(const double*, const double*, double, int, double*, double*, int*);
}
static const char* kDir = ivlam1_dir();
using Fn = bool (*)(const Case&, double*, double*);
static bool f_fast(const Case& k, double* a, double* b) { return glam::solve0(k.r1, k.r2, k.tof, 1, false, a, b) > 0; }
static bool f_izzo(const Case& k, double* a, double* b) { return izzo_lean::solve0(k.r1, k.r2, k.tof, 1, false, a, b) > 0; }
static bool f_good(const Case& k, double* a, double* b) { double x[2][3], y[2][3]; int n = gooding_full::solve(k.r1, k.r2, k.tof, 1, 0, x, y); std::memcpy(a, x[0], 24); std::memcpy(b, y[0], 24); return n >= 1; }
static bool f_iv1(const Case& k, double* a, double* b) { int info; c_ivlam1_zerorev(k.r1, k.r2, k.tof, k.theta > M_PI ? -1 : 1, a, b, &info); return info >= 0; }
struct S { const char* n; Fn f; };
static const S kS[] = {{"g-lam", f_fast}, {"izzo_lean", f_izzo}, {"gooding_cpp", f_good}, {"ivlam1_hires", f_iv1}};
static std::vector<Case> load(const char* p) { FILE* f = std::fopen(p, "rb"); int64_t n; std::fread(&n, 8, 1, f); std::vector<Case> c(n);
    for (auto& k : c) { double r[8]; std::fread(r, 8, 8, f); std::memcpy(k.r1, r, 24); std::memcpy(k.r2, r + 3, 24); k.tof = r[6]; k.theta = r[7]; } std::fclose(f); return c; }
static double rel(const double* a, const double* b) { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]); }
int main(int argc, char** argv) {
    std::freopen(null_device(), "a", stderr);
    if (int info = c_ivlam1_init(kDir, (int)std::strlen(kDir)); info != 0) { std::printf("ivLam1 init failed %d\n", info); return 1; }
    auto cs = load(argv[2]);
    if (std::string(argv[1]) == "acc") {
        FILE* f = std::fopen(argv[3], "rb"); int64_t n; std::fread(&n, 8, 1, f); std::vector<std::array<double, 7>> r(n); std::fread(r.data(), 8, 7 * n, f);
        for (auto& s : kS) { std::vector<double> e; size_t fails = 0;
            for (size_t i = 0; i < cs.size(); ++i) { double a[3] = {NAN, NAN, NAN}, b[3] = {NAN, NAN, NAN}; bool ok = s.f(cs[i], a, b);
                double er = ok ? std::max(rel(a, r[i].data()), rel(b, r[i].data() + 3)) : INFINITY; if (!std::isfinite(er)) er = INFINITY; if (!(er < 1e-8)) ++fails; e.push_back(er); }
            std::sort(e.begin(), e.end()); std::printf("%-13s median %.2e p99.9 %.2e max %.2e fails %zu\n", s.n, e[e.size() / 2], e[e.size() * 999 / 1000], e.back(), fails); }
    } else {
        int reps = argc > 3 ? std::atoi(argv[3]) : 5; std::vector<std::vector<double>> t(std::size(kS)); double sink = 0;
        for (int rr = 0; rr <= reps; ++rr) for (size_t si = 0; si < std::size(kS); ++si) { auto t0 = std::chrono::steady_clock::now();
            for (auto& k : cs) { double a[3], b[3]; kS[si].f(k, a, b); sink += a[0]; }
            if (rr) t[si].push_back(std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size()); }
        for (size_t si = 0; si < std::size(kS); ++si) { std::sort(t[si].begin(), t[si].end()); std::printf("%-13s %8.1f ns\n", kS[si].n, t[si][0]); }
        if (sink == 1.2345) std::printf("!");
    }
}
