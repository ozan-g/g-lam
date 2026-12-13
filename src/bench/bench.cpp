// Benchmark harness.
//   bench acc  <cases.bin> <ref.bin>        accuracy of every solver vs 60-digit reference
//   bench time <cases.bin> [reps]           ns per solve, solvers interleaved round-robin
// All solvers: zero-rev, prograde, mu = 1.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include "paths.hpp"
#include <cstring>
#include <functional>
#include <string>
#include <vector>
#include "cases.hpp"
#include "../baselines/izzo_lean.hpp"
#include "../../include/glam/glam.hpp"
#include "../baselines/gooding_full.hpp"
#include "../baselines/classic.hpp"

extern "C" {
int c_ivlam_init(const char* path, int n);
void c_ivlam_singlen(const double* r1, const double* r2, double tof, int dir, int ntilde, double* v1, double* v2, int* info);
void c_fat_izzo(const double* r1, const double* r2, double tof, int long_way, double* v1, double* v2, int* ok);
void c_fat_gooding(const double* r1, const double* r2, double tof, int long_way, double* v1, double* v2, int* ok);
void c_fat_arora(const double* r1, const double* r2, double tof, int long_way, double* v1, double* v2);
}

static const char* kTree = ivlam_tree_path();

// Returns true if the solver reports success.
using SolveFn = bool (*)(const Case&, double v1[3], double v2[3]);

static bool s_izzo_lean(const Case& k, double v1[3], double v2[3]) {
    return izzo_lean::solve0(k.r1, k.r2, k.tof, 1.0, false, v1, v2) > 0;
}
static bool s_glam(const Case& k, double v1[3], double v2[3]) {
    return glam::solve0(k.r1, k.r2, k.tof, 1.0, false, v1, v2) > 0;
}
static bool s_gooding_cpp(const Case& k, double v1[3], double v2[3]) {
    double a[2][3], b[2][3];
    const int n = gooding_full::solve(k.r1, k.r2, k.tof, 1.0, 0, a, b);
    for (int j = 0; j < 3; ++j) { v1[j] = a[0][j]; v2[j] = b[0][j]; }
    return n >= 1;
}
static bool s_ivlam2(const Case& k, double v1[3], double v2[3]) {
    int info; c_ivlam_singlen(k.r1, k.r2, k.tof, k.theta > M_PI ? -1 : 1, 0, v1, v2, &info); return info >= 0;
}
static bool s_fat_izzo(const Case& k, double v1[3], double v2[3]) {
    int ok; c_fat_izzo(k.r1, k.r2, k.tof, k.theta > M_PI, v1, v2, &ok); return ok;
}
static bool s_fat_gooding(const Case& k, double v1[3], double v2[3]) {
    int ok; c_fat_gooding(k.r1, k.r2, k.tof, k.theta > M_PI, v1, v2, &ok); return ok;
}
static bool s_fat_arora(const Case& k, double v1[3], double v2[3]) {
    c_fat_arora(k.r1, k.r2, k.tof, k.theta > M_PI, v1, v2); return true;
}

// Vallado's code is tuned for km, s and Earth (its starting psi uses log(t[s]) and its TOF tolerance is
// 1e-7 s): it is run in those native units (distance unit 6778 km, i.e. LEO) with its original tolerance
// and iteration cap, which gives it its lowest failure rate (docs/benchmark_fairness.md).
static bool s_vallado(const Case& k, double v1[3], double v2[3]) {
    constexpr double L = 6778.0, MU = 398600.4418;
    static const double Ts = std::sqrt(L * L * L / MU), V = L / Ts;
    const double r1[3] = {k.r1[0] * L, k.r1[1] * L, k.r1[2] * L}, r2[3] = {k.r2[0] * L, k.r2[1] * L, k.r2[2] * L};
    const double t = k.tof * Ts;
    const bool ok = classic::vallado::solve(r1, r2, t, MU, v1, v2, 1e-7 / t, 40);
    for (int j = 0; j < 3; ++j) { v1[j] /= V; v2[j] /= V; }
    return ok;
}
static bool s_battin(const Case& k, double v1[3], double v2[3]) { return classic::vallado::battin(k.r1, k.r2, k.tof, 1.0, v1, v2); }
static bool s_avanzini(const Case& k, double v1[3], double v2[3]) { return classic::avanzini::solve(k.r1, k.r2, k.tof, 1.0, v1, v2); }
static bool s_gauss(const Case& k, double v1[3], double v2[3]) { return classic::gauss::solve(k.r1, k.r2, k.tof, 1.0, v1, v2); }
static bool s_mcelreath(const Case& k, double v1[3], double v2[3]) { return classic::mcelreath::solve(k.r1, k.r2, k.tof, 1.0, 0, true, v1, v2); }

struct Solver { const char* name; SolveFn fn; };
static const Solver kSolvers[] = {
    {"g-lam", s_glam}, {"izzo_lean", s_izzo_lean}, {"ivlam2", s_ivlam2}, {"fat_izzo", s_fat_izzo},
    {"gooding_cpp", s_gooding_cpp}, {"fat_gooding", s_fat_gooding}, {"fat_arora", s_fat_arora},
    {"mcelreath", s_mcelreath}, {"vallado", s_vallado}, {"battin", s_battin}, {"avanzini", s_avanzini}, {"gauss", s_gauss},
};

static std::vector<Case> load_cases(const char* path) {
    FILE* f = std::fopen(path, "rb");
    if (!f) { std::perror(path); std::exit(1); }
    int64_t n; std::fread(&n, 8, 1, f);
    std::vector<Case> cs(n);
    for (auto& k : cs) {
        double rec[8]; std::fread(rec, 8, 8, f);
        std::memcpy(k.r1, rec, 24); std::memcpy(k.r2, rec + 3, 24); k.tof = rec[6]; k.theta = rec[7];
    }
    std::fclose(f);
    return cs;
}

static std::vector<std::array<double, 7>> load_ref(const char* path) {
    FILE* f = std::fopen(path, "rb");
    if (!f) { std::perror(path); std::exit(1); }
    int64_t n; std::fread(&n, 8, 1, f);
    std::vector<std::array<double, 7>> r(n);
    std::fread(r.data(), 8, 7 * n, f);
    std::fclose(f);
    return r;
}

static double rel(const double a[3], const double b[3]) {
    const double d = std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    return d / std::hypot(b[0], b[1], b[2]);
}

static int run_acc(const char* cpath, const char* rpath, bool csv) {
    auto cs = load_cases(cpath);
    auto ref = load_ref(rpath);
    if (!csv) std::printf("%-12s %10s %10s %10s %10s %8s\n", "solver", "median", "p99", "p99.9", "max", "fails");
    for (auto& s : kSolvers) {
        std::vector<double> e; size_t fails = 0;
        for (size_t i = 0; i < cs.size(); ++i) {
            double v1[3] = {NAN, NAN, NAN}, v2[3] = {NAN, NAN, NAN};
            const bool ok = s.fn(cs[i], v1, v2);
            double err = ok ? std::max(rel(v1, ref[i].data()), rel(v2, ref[i].data() + 3)) : INFINITY;
            if (!std::isfinite(err)) err = INFINITY;
            if (!(err < 1e-8)) ++fails;
            e.push_back(err);
        }
        std::sort(e.begin(), e.end());
        auto q = [&](double p) { return e[std::min(e.size() - 1, (size_t)(p * e.size()))]; };
        if (csv) std::printf("%s,%s,%.3e,%.3e,%.3e,%.3e,%zu,%zu\n", cpath, s.name, q(0.5), q(0.99), q(0.999), e.back(), fails, e.size());
        else std::printf("%-12s %10.2e %10.2e %10.2e %10.2e %8zu\n", s.name, q(0.5), q(0.99), q(0.999), e.back(), fails);
    }
    return 0;
}

static int run_time(const char* cpath, int reps, bool csv) {
    auto cs = load_cases(cpath);
    const size_t ns = std::size(kSolvers);
    std::vector<std::vector<double>> t(ns);
    double sink = 0;
    for (int r = 0; r < reps + 1; ++r) {          // first round = warm-up, discarded
        for (size_t s = 0; s < ns; ++s) {
            const auto fn = kSolvers[s].fn;
            const auto t0 = std::chrono::steady_clock::now();
            for (const auto& k : cs) {
                double v1[3], v2[3];
                fn(k, v1, v2);
                sink += v1[0] + v2[2];
            }
            const auto t1 = std::chrono::steady_clock::now();
            if (r > 0) t[s].push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / cs.size());
        }
    }
    if (!csv) std::printf("%-12s %10s %10s   (ns per solve, %zu cases, %d reps)\n", "solver", "min", "median", cs.size(), reps);
    for (size_t s = 0; s < ns; ++s) {
        std::sort(t[s].begin(), t[s].end());
        if (csv) std::printf("%s,%s,%.2f,%.2f\n", cpath, kSolvers[s].name, t[s].front(), t[s][t[s].size() / 2]);
        else std::printf("%-12s %10.1f %10.1f\n", kSolvers[s].name, t[s].front(), t[s][t[s].size() / 2]);
    }
    std::fprintf(stderr, "sink %g\n", sink);
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: bench acc <cases> <ref> | bench time <cases> [reps]\n"); return 1; }
    const bool csv = std::getenv("CSV") != nullptr;
    std::freopen(null_device(), "a", stderr);  // silence ivLam load chatter on stdout? (ivLam prints to unit 6)
    if (int info = c_ivlam_init(kTree, (int)std::strlen(kTree)); info != 0) { std::printf("ivLam init failed %d\n", info); return 1; }
    const std::string mode = argv[1];
    if (mode == "acc" && argc >= 4) return run_acc(argv[2], argv[3], csv);
    if (mode == "time") return run_time(argv[2], argc > 3 ? std::atoi(argv[3]) : 5, csv);
    return 1;
}
