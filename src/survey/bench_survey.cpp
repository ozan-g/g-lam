// Solver survey harness (2026-11-27), derived from src/bench/bench_same.cpp. Same metrics and timing.
// Same-compiler benchmark harness. The C++ solvers come from kernels.cpp, which is compiled
// separately (by clang or by GCC, see build_same.sh); the Fortran solvers are always compiled by
// GCC's gfortran. With the GCC kernels, every solver in the run is compiled by GCC 16.2 at
// -O3 -mcpu=native. The harness itself (I/O, timing) is identical for every solver.
//
//   bench_same acc  <cases> <ref> [cond]   zero-rev accuracy (CSV with CSV=1)
//   bench_same time <cases> [reps]         zero-rev timing
//   bench_same macc <cases> <ref> [cond]   multi-rev accuracy (both solutions)
// With a conditioning file (validation/condition.py), an extra column "fails>10k" counts failures
// relative to each case's conditioning floor kappa: err > max(1e-8, 10 kappa); existence
// disagreements on cases with kappa = inf (existence not determined by the inputs) are not counted.
//   bench_same mtime <cases> [reps]        multi-rev timing
// Timing: every rep runs all solvers over the same case array, in a freshly shuffled solver order
// (removes order and thermal-drift bias); the first rep is a discarded warm-up. Reports min,
// median and the interquartile range of the per-rep ns/solve.
// Compile with -DWITH_IVLAM1 to include ivLam 1.06 instead of ivLam2 + toolkit (module clash).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>
#include "../bench/paths.hpp"

extern "C" {
const char* k_compiler();
int k_glam(const double*, const double*, double, double, double*, double*);
int k_izzo(const double*, const double*, double, double, double*, double*);
int k_gooding(const double*, const double*, double, double, double*, double*);
int km_glam(const double*, const double*, double, double, int, double*);
int km_izzo(const double*, const double*, double, double, int, double*);
int km_gooding(const double*, const double*, double, double, int, double*);
int c_ivlam_init(const char* path, int n);
void c_ivlam_singlen(const double*, const double*, double, int, int, double*, double*, int*);
void c_ivlam_both(const double*, const double*, double, int, int, double*, double*, double*, double*, int*);
void c_ccs_one(const double*, const double*, double, int, int, int, double*, double*, int*);
void c_ccs_init();
void c_ccs_api(const double*, const double*, double, int, int, int, double*, double*, int*);
void c_exact(const double*, const double*, double, double*, double*);
void excali_solve(const double*, const double*, double, double, int, int, int, double*, double*, int*);
#ifdef WITH_FASTLAMBERT
int k_fastlambert(const double*, const double*, double, double, double*, double*);
#endif
#ifdef WITH_ALL  // every solver of the main benchmark but ivLam1 too, and g-lam 2.1 (validation/v21/compare.sh)
int k_mcelreath(const double*, const double*, double, double, double*, double*);
int k_vallado(const double*, const double*, double, double, double*, double*);
int k_battin(const double*, const double*, double, double, double*, double*);
int k_avanzini(const double*, const double*, double, double, double*, double*);
int k_gauss(const double*, const double*, double, double, double*, double*);
int km_mcelreath(const double*, const double*, double, double, int, double*);
void c_fat_arora(const double*, const double*, double, int, double*, double*);
int k_glam21(const double*, const double*, double, double, double*, double*);
int km_glam21(const double*, const double*, double, double, int, double*);
int km_glam21_two(const double*, const double*, double, double, int, double*);
#endif
}
#include "survey_ports.hpp"

using F0 = int (*)(const double*, const double*, double, double, double*, double*);
using FM = int (*)(const double*, const double*, double, double, int, double*);
static inline int dir_of(double th) { return th > M_PI ? -1 : 1; }
static int k_ivlam2(const double* a, const double* b, double t, double th, double* v1, double* v2) {
    int info; c_ivlam_singlen(a, b, t, dir_of(th), 0, v1, v2, &info); return info >= 0;
}
static int km_ivlam2(const double* a, const double* b, double t, double th, int M, double* o) {
    int info; c_ivlam_both(a, b, t, dir_of(th), M, o, o + 3, o + 6, o + 9, &info); return info >= 0 && info != 5;
}
static bool okst(int s) { return s == 0 || s == 1 || s == 2; }
static int k_ccs(const double* a, const double* b, double t, double th, double* v1, double* v2) { int s; c_ccs_one(a, b, t, dir_of(th), 0, -1, v1, v2, &s); return okst(s); }
static int k_ccs_api(const double* a, const double* b, double t, double th, double* v1, double* v2) { int s; c_ccs_api(a, b, t, dir_of(th), 0, -1, v1, v2, &s); return okst(s); }
static int k_excali(const double* a, const double* b, double t, double th, double* v1, double* v2) { int s; excali_solve(a, b, t, 1.0, dir_of(th), 0, -1, v1, v2, &s); return okst(s); }
static int k_exact(const double* a, const double* b, double t, double, double* v1, double* v2) { c_exact(a, b, t, v1, v2); return std::isfinite(v1[0] + v2[0]); }
static int km_ccs(const double* a, const double* b, double t, double th, int M, double* o) {
    int s1, s2; c_ccs_one(a, b, t, dir_of(th), M, -1, o, o + 3, &s1); c_ccs_one(a, b, t, dir_of(th), M, 1, o + 6, o + 9, &s2); return okst(s1) && okst(s2);
}
static int km_ccs_api(const double* a, const double* b, double t, double th, int M, double* o) {
    int s1, s2; c_ccs_api(a, b, t, dir_of(th), M, -1, o, o + 3, &s1); c_ccs_api(a, b, t, dir_of(th), M, 1, o + 6, o + 9, &s2); return okst(s1) && okst(s2);
}
static int km_excali(const double* a, const double* b, double t, double th, int M, double* o) {
    int s1, s2; excali_solve(a, b, t, 1.0, dir_of(th), M, -1, o, o + 3, &s1); excali_solve(a, b, t, 1.0, dir_of(th), M, 1, o + 6, o + 9, &s2); return okst(s1) && okst(s2);
}

#ifdef WITH_ALL
static int k_arora(const double* a, const double* b, double t, double th, double* v1, double* v2) {
    c_fat_arora(a, b, t, th > M_PI, v1, v2); return std::isfinite(v1[0] + v2[0]);
}
#endif

struct S0 { const char* name; F0 fn; };
struct SM { const char* name; FM fn; };
// SKIP=name1,name2 leaves those solvers out (e.g. Gooding on M up to 1e8,
// whose cost grows with M; its 2.6 M results come from the main campaign).
static bool skipped(const char* name) {
    const char* e = std::getenv("SKIP");
    if (!e) return false;
    std::string list = std::string(",") + e + ",";
    return list.find(std::string(",") + name + ",") != std::string::npos;
}

static const S0 kZero[] = {
#ifdef WITH_ALL
    {"g-lam", k_glam21}, {"g-lam_headers", k_glam}, {"mcelreath", k_mcelreath}, {"vallado", k_vallado}, {"battin", k_battin},
    {"avanzini", k_avanzini}, {"gauss", k_gauss}, {"arora_fat", k_arora},
#else
    {"g-lam", k_glam},
#endif
    {"izzo", k_izzo}, {"gooding", k_gooding}, {"ivlam2", k_ivlam2},
    {"ccs", k_ccs}, {"ccs_api", k_ccs_api}, {"excali", k_excali}, {"exact_v22", k_exact},
    SURVEY_ZERO
#ifdef WITH_FASTLAMBERT
    {"fastlambert", k_fastlambert},
#endif
};
static const SM kMrev[] = {
#ifdef WITH_ALL
    {"g-lam", km_glam21}, {"g-lam_two_calls", km_glam21_two}, {"g-lam_headers", km_glam}, {"mcelreath", km_mcelreath},
#else
    {"g-lam", km_glam},
#endif
    {"izzo", km_izzo}, {"gooding", km_gooding}, {"ivlam2", km_ivlam2},
    {"ccs", km_ccs}, {"ccs_api", km_ccs_api}, {"excali", km_excali},
    SURVEY_MREV
};

struct Rec { double r1[3], r2[3], tof, theta; int M; };
static std::vector<Rec> load(const char* p, int width) {
    FILE* f = std::fopen(p, "rb");
    if (!f) { std::perror(p); std::exit(1); }
    int64_t n; std::fread(&n, 8, 1, f);
    std::vector<Rec> v(n);
    for (auto& k : v) {
        double r[9] = {0}; std::fread(r, 8, width, f);
        std::memcpy(k.r1, r, 24); std::memcpy(k.r2, r + 3, 24); k.tof = r[6]; k.theta = r[7]; k.M = width > 8 ? (int)r[8] : 0;
    }
    std::fclose(f);
    return v;
}
static std::vector<double> load_ref(const char* p, int width, size_t n) {
    FILE* f = std::fopen(p, "rb");
    if (!f) { std::perror(p); std::exit(1); }
    int64_t m; std::fread(&m, 8, 1, f);
    std::vector<double> r(width * m); std::fread(r.data(), 8, width * m, f); std::fclose(f);
    if ((size_t)m != n) { std::fprintf(stdout, "reference size mismatch\n"); std::exit(1); }
    return r;
}
static double rel(const double* a, const double* b) { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]); }

static std::vector<double> g_cond;  // per-case conditioning floor (empty: none given)
static size_t g_cfails = 0;
static bool cond_fail(size_t i, double err) {
    if (g_cond.empty()) return false;
    return !(err <= std::max(1e-8, 10.0 * g_cond[i]));
}
static void report_acc(const char* set, const char* name, std::vector<double>& e, size_t fails, bool csv, size_t extra = 0) {
    std::sort(e.begin(), e.end());
    auto q = [&](double p) { return e.empty() ? NAN : e[std::min(e.size() - 1, (size_t)(p * e.size()))]; };
    if (csv) std::printf("%s,%s,%s,%.3e,%.3e,%.3e,%.3e,%zu,%zu,%zu,%zd\n", k_compiler(), set, name, q(.5), q(.99), q(.999), e.empty() ? NAN : e.back(), fails, e.size(), extra, g_cond.empty() ? (ssize_t)-1 : (ssize_t)g_cfails);
    else if (g_cond.empty()) std::printf("%-13s %10.2e %10.2e %10.2e %10.2e %7zu %7zu\n", name, q(.5), q(.99), q(.999), e.empty() ? NAN : e.back(), fails, extra);
    else std::printf("%-13s %10.2e %10.2e %10.2e %10.2e %7zu %7zu %9zu\n", name, q(.5), q(.99), q(.999), e.empty() ? NAN : e.back(), fails, extra, g_cfails);
    g_cfails = 0;
}

template <class Run>
static void timing(const char* set, size_t ns, const char* const* names, int reps, bool csv, Run run) {
    std::vector<std::vector<double>> t(ns);
    std::vector<size_t> order(ns);
    for (size_t i = 0; i < ns; ++i) order[i] = i;
    order.erase(std::remove_if(order.begin(), order.end(), [&](size_t i) { return skipped(names[i]); }), order.end());
    std::mt19937 rng(12345);
    for (int r = 0; r <= reps; ++r) {
        std::shuffle(order.begin(), order.end(), rng);
        for (size_t s : order) {
            const double v = run(s);
            if (r > 0) t[s].push_back(v);
        }
    }
    if (!csv) std::printf("%-13s %9s %9s %9s %9s   (ns per call; compiler: %s)\n", "solver", "min", "median", "q25", "q75", k_compiler());
    for (size_t s = 0; s < ns; ++s) {
        if (t[s].empty()) continue;
        auto& v = t[s]; std::sort(v.begin(), v.end());
        const double q25 = v[v.size() / 4], q75 = v[(3 * v.size()) / 4], med = v[v.size() / 2];
        if (csv) std::printf("%s,%s,%s,%.2f,%.2f,%.2f,%.2f\n", k_compiler(), set, names[s], v.front(), med, q25, q75);
        else std::printf("%-13s %9.1f %9.1f %9.1f %9.1f\n", names[s], v.front(), med, q25, q75);
    }
}

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: see header\n"); return 1; }
    const bool csv = std::getenv("CSV") != nullptr;
    std::freopen(null_device(), "a", stderr);
{ const char* t = ivlam_tree_path(); if (c_ivlam_init(t, (int)std::strlen(t)) != 0) { std::printf("ivLam2 init failed\n"); return 1; } }
    c_ccs_init();
    const char* mode = argv[1];
    const char* set = argv[2];
    if (argc > 4 && (!std::strcmp(mode, "acc") || !std::strcmp(mode, "macc"))) {
        FILE* f = std::fopen(argv[4], "rb");
        if (!f) { std::perror(argv[4]); return 1; }
        int64_t n; std::fread(&n, 8, 1, f); g_cond.resize(n); std::fread(g_cond.data(), 8, n, f); std::fclose(f);
    }
    double sink = 0;
    if (!std::strcmp(mode, "why") || !std::strcmp(mode, "mwhy")) {
        // failure categories: refused (error status), non-finite output, wrong finite answer (> 1e-8)
        const bool m = mode[0] == 'm';
        auto cs = load(set, m ? 9 : 8);
        auto ref = load_ref(argv[3], m ? 14 : 7, cs.size());
        std::printf("%-13s %9s %9s %9s %9s  (%s)\n", "solver", "refused", "nonfinite", "wrong", "exist?", set);
        const size_t ns = m ? std::size(kMrev) : std::size(kZero);
        for (size_t si = 0; si < ns; ++si) {
            size_t refused = 0, nonfin = 0, wrong = 0, exw = 0;
            for (size_t i = 0; i < cs.size(); ++i) {
                const Rec& k = cs[i];
                if (!m) {
                    double v1[3] = {NAN, NAN, NAN}, v2[3] = {NAN, NAN, NAN};
                    const int ok = kZero[si].fn(k.r1, k.r2, k.tof, k.theta, v1, v2);
                    if (!ok) { ++refused; continue; }
                    const double e = std::max(rel(v1, &ref[7 * i]), rel(v2, &ref[7 * i + 3]));
                    if (!std::isfinite(e)) ++nonfin; else if (!(e < 1e-8)) ++wrong;
                } else {
                    double o[12]; std::fill(o, o + 12, NAN);
                    const bool ok = kMrev[si].fn(k.r1, k.r2, k.tof, k.theta, k.M, o);
                    const double* R = &ref[14 * i]; const bool ex = R[0] > 0;
                    if (ok != ex) { ++exw; if (ex) ++refused; continue; }
                    if (!ex) continue;
                    double eA = std::max({rel(o, R + 1), rel(o + 3, R + 4), rel(o + 6, R + 7), rel(o + 9, R + 10)});
                    eA = std::min(eA, std::max({rel(o, R + 7), rel(o + 3, R + 10), rel(o + 6, R + 1), rel(o + 9, R + 4)}));
                    if (!std::isfinite(eA)) ++nonfin; else if (!(eA < 1e-8)) ++wrong;
                }
            }
            std::printf("%-13s %9zu %9zu %9zu %9zu\n", m ? kMrev[si].name : kZero[si].name, refused, nonfin, wrong, exw);
        }
        return 0;
    }
    if (!std::strcmp(mode, "acc") || !std::strcmp(mode, "time")) {
        auto cs = load(set, 8);
        if (!std::strcmp(mode, "acc")) {
            auto ref = load_ref(argv[3], 7, cs.size());
            if (!csv) std::printf("%-13s %10s %10s %10s %10s %7s %7s %9s  (compiler: %s)\n", "solver", "median", "p99", "p99.9", "max", "fails", "", g_cond.empty() ? "" : "fails>10k", k_compiler());
            for (auto& s : kZero) {
                if (skipped(s.name)) continue;
                std::vector<double> e; size_t fails = 0;
                for (size_t i = 0; i < cs.size(); ++i) {
                    double v1[3] = {NAN, NAN, NAN}, v2[3] = {NAN, NAN, NAN};
                    const int ok = s.fn(cs[i].r1, cs[i].r2, cs[i].tof, cs[i].theta, v1, v2);
                    double err = ok ? std::max(rel(v1, &ref[7 * i]), rel(v2, &ref[7 * i + 3])) : INFINITY;
                    if (!std::isfinite(err)) err = INFINITY;
                    if (!(err < 1e-8)) ++fails;
                    if (cond_fail(i, err)) ++g_cfails;
                    e.push_back(err);
                }
                report_acc(set, s.name, e, fails, csv);
            }
        } else {
            const int reps = argc > 3 ? std::atoi(argv[3]) : 7;
            const size_t ns = std::size(kZero);
            std::vector<const char*> names(ns);
            for (size_t i = 0; i < ns; ++i) names[i] = kZero[i].name;
            timing(set, ns, names.data(), reps, csv, [&](size_t s) {
                const F0 fn = kZero[s].fn;
                const auto t0 = std::chrono::steady_clock::now();
                for (const auto& k : cs) { double v1[3], v2[3]; fn(k.r1, k.r2, k.tof, k.theta, v1, v2); sink += v1[0] + v2[2]; }
                return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size();
            });
        }
    } else {
        auto cs = load(set, 9);
        if (!std::strcmp(mode, "macc")) {
            auto ref = load_ref(argv[3], 14, cs.size());
            if (!csv) std::printf("%-13s %10s %10s %10s %10s %7s %7s %9s  (compiler: %s)\n", "solver", "median", "p99", "p99.9", "max", "fails", "exist?", g_cond.empty() ? "" : "fails>10k", k_compiler());
            for (auto& s : kMrev) {
                if (skipped(s.name)) continue;
                std::vector<double> e; size_t fails = 0, exist_wrong = 0;
                for (size_t i = 0; i < cs.size(); ++i) {
                    double o[12]; std::fill(o, o + 12, NAN);
                    const bool ok = s.fn(cs[i].r1, cs[i].r2, cs[i].tof, cs[i].theta, cs[i].M, o);
                    const double* R = &ref[14 * i];
                    const bool ex = R[0] > 0;
                    if (ok != ex) {
                        ++exist_wrong;
                        if (!g_cond.empty() && std::isfinite(g_cond[i])) ++g_cfails;
                        if (ex) { ++fails; e.push_back(INFINITY); }
                        continue;
                    }
                    if (!ex) continue;
                    double eA = std::max({rel(o, R + 1), rel(o + 3, R + 4), rel(o + 6, R + 7), rel(o + 9, R + 10)});
                    const double eB = std::max({rel(o, R + 7), rel(o + 3, R + 10), rel(o + 6, R + 1), rel(o + 9, R + 4)});
                    eA = std::min(eA, eB);  // branch order differs between solvers' APIs
                    if (!std::isfinite(eA)) eA = INFINITY;
                    if (!(eA < 1e-8)) ++fails;
                    if (cond_fail(i, eA)) ++g_cfails;
                    e.push_back(eA);
                }
                report_acc(set, s.name, e, fails, csv, exist_wrong);
            }
        } else {
            const int reps = argc > 3 ? std::atoi(argv[3]) : 7;
            const size_t ns = std::size(kMrev);
            std::vector<const char*> names(ns);
            for (size_t i = 0; i < ns; ++i) names[i] = kMrev[i].name;
            timing(set, ns, names.data(), reps, csv, [&](size_t s) {
                const FM fn = kMrev[s].fn;
                const auto t0 = std::chrono::steady_clock::now();
                for (const auto& k : cs) { double o[12]; if (fn(k.r1, k.r2, k.tof, k.theta, k.M, o)) sink += o[0] + o[6]; }
                return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size();
            });
        }
    }
    if (sink == 1.2345) std::printf("!");
    return 0;
}
