// Ablation harness: every variant of g-lam (see abl_variant.cpp and glam.hpp) on the same cases.
//   bench_abl acc   <cases> <ref>     zero-rev accuracy, failures and iterations per variant
//   bench_abl time  <cases> [reps]    zero-rev ns/solve, variants interleaved in shuffled order
//   bench_abl macc  <cases> <ref>     multi-rev accuracy (both branches)
//   bench_abl mtime <cases> [reps]    multi-rev timing
//   bench_abl all   <cases> <Mmax> [reps]   solve_all ns/call and solution counts (TMIN ablation)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

#define DECL(V) extern "C" int V##_solve0(const double*, const double*, double, double*, double*, int*); \
                extern "C" int V##_solveM(const double*, const double*, double, int, double*, int*); \
                extern "C" int V##_solve_all(const double*, const double*, double, int, double*, int);
DECL(base) DECL(tof) DECL(guess) DECL(geom) DECL(fast) DECL(bracket) DECL(stop) DECL(domain) DECL(tmin) DECL(none3)
struct V { const char* name; int (*s0)(const double*, const double*, double, double*, double*, int*);
           int (*sM)(const double*, const double*, double, int, double*, int*);
           int (*sA)(const double*, const double*, double, int, double*, int); };
#define ENT(N, V) {N, V##_solve0, V##_solveM, V##_solve_all}
static const V kV[] = {
    ENT("g-lam (all on)", base), ENT("-S1 TOF formula", tof), ENT("-S2 guess tables", guess), ENT("-S3 geometry", geom),
    ENT("-S4 fast path", fast), ENT("-S1-S2-S3-S4", none3),
    ENT("-R1 bracket", bracket), ENT("-R2 stop scale", stop), ENT("-R3 compact domain", domain), ENT("-R4 Tmin bound", tmin),
};
struct Rec { double r1[3], r2[3], tof, theta; int M; };
static std::vector<Rec> load(const char* p, int w) {
    FILE* f = std::fopen(p, "rb"); if (!f) { std::perror(p); std::exit(1); }
    int64_t n; std::fread(&n, 8, 1, f); std::vector<Rec> v(n);
    for (auto& k : v) { double r[9] = {0}; std::fread(r, 8, w, f); std::memcpy(k.r1, r, 24); std::memcpy(k.r2, r + 3, 24); k.tof = r[6]; k.theta = r[7]; k.M = w > 8 ? (int)r[8] : 0; }
    std::fclose(f); return v;
}
static std::vector<double> load_ref(const char* p, int w) {
    FILE* f = std::fopen(p, "rb"); int64_t n; std::fread(&n, 8, 1, f); std::vector<double> r(w * n); std::fread(r.data(), 8, w * n, f); std::fclose(f); return r;
}
static double rel(const double* a, const double* b) { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]); }
template <class Run> static void timing(const char* set, int reps, Run run) {
    const size_t ns = std::size(kV); std::vector<std::vector<double>> t(ns); std::vector<size_t> ord(ns);
    for (size_t i = 0; i < ns; ++i) ord[i] = i;
    std::mt19937 rng(7);
    for (int r = 0; r <= reps; ++r) { std::shuffle(ord.begin(), ord.end(), rng); for (size_t s : ord) { const double v = run(s); if (r) t[s].push_back(v); } }
    for (size_t s = 0; s < ns; ++s) { auto& v = t[s]; std::sort(v.begin(), v.end());
        std::printf("%s,%s,time,%.2f,%.2f,%.2f,%.2f\n", set, kV[s].name, v.front(), v[v.size() / 2], v[v.size() / 4], v[3 * v.size() / 4]); }
}
int main(int argc, char** argv) {
    const char* mode = argv[1]; const char* set = argv[2]; double sink = 0;
    if (!std::strcmp(mode, "acc") || !std::strcmp(mode, "macc")) {
        const bool m = mode[0] == 'm';
        auto cs = load(set, m ? 9 : 8); auto ref = load_ref(argv[3], m ? 14 : 7);
        for (auto& v : kV) {
            std::vector<double> e; size_t fails = 0, exw = 0; long its = 0, itmax = 0;
            for (size_t i = 0; i < cs.size(); ++i) {
                const Rec& k = cs[i]; int it = 0; double err;
                if (!m) {
                    double v1[3] = {NAN}, v2[3] = {NAN};
                    const int ok = v.s0(k.r1, k.r2, k.tof, v1, v2, &it);
                    err = ok ? std::max(rel(v1, &ref[7 * i]), rel(v2, &ref[7 * i + 3])) : INFINITY;
                } else {
                    double o[12]; std::fill(o, o + 12, NAN);
                    const bool ok = v.sM(k.r1, k.r2, k.tof, k.M, o, &it); const double* R = &ref[14 * i]; const bool ex = R[0] > 0;
                    if (ok != ex) { ++exw; if (ex) { ++fails; e.push_back(INFINITY); } continue; }
                    if (!ex) continue;
                    err = std::max({rel(o, R + 1), rel(o + 3, R + 4), rel(o + 6, R + 7), rel(o + 9, R + 10)});
                }
                if (!std::isfinite(err)) err = INFINITY;
                if (!(err < 1e-8)) ++fails;
                e.push_back(err); its += it; itmax = std::max<long>(itmax, it);
            }
            std::sort(e.begin(), e.end());
            auto q = [&](double p) { return e.empty() ? NAN : e[std::min(e.size() - 1, (size_t)(p * e.size()))]; };
            std::printf("%s,%s,acc,%.3e,%.3e,%.3e,%zu,%zu,%.3f,%ld\n", set, v.name, q(.5), q(.999), e.empty() ? NAN : e.back(), fails, exw, e.empty() ? 0.0 : (double)its / e.size(), itmax);
        }
    } else if (!std::strcmp(mode, "time")) {
        auto cs = load(set, 8); const int reps = argc > 3 ? std::atoi(argv[3]) : 7;
        timing(set, reps, [&](size_t s) { auto f = kV[s].s0; const auto t0 = std::chrono::steady_clock::now();
            for (auto& k : cs) { double a[3], b[3]; int it; f(k.r1, k.r2, k.tof, a, b, &it); sink += a[0]; }
            return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size(); });
    } else if (!std::strcmp(mode, "mtime")) {
        auto cs = load(set, 9); const int reps = argc > 3 ? std::atoi(argv[3]) : 7;
        timing(set, reps, [&](size_t s) { auto f = kV[s].sM; const auto t0 = std::chrono::steady_clock::now();
            for (auto& k : cs) { double o[12]; int it; if (f(k.r1, k.r2, k.tof, k.M, o, &it)) sink += o[0]; }
            return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size(); });
    } else if (!std::strcmp(mode, "all")) {
        auto cs = load(set, 8); const int Mmax = std::atoi(argv[3]); const int reps = argc > 4 ? std::atoi(argv[4]) : 5;
        std::vector<double> buf(3 * (2 * Mmax + 1));
        for (auto& v : kV) { long tot = 0; for (auto& k : cs) tot += v.sA(k.r1, k.r2, k.tof, Mmax, buf.data(), 2 * Mmax + 1);
            std::printf("%s,%s,count,%ld\n", set, v.name, tot); }
        timing(set, reps, [&](size_t s) { auto f = kV[s].sA; const auto t0 = std::chrono::steady_clock::now();
            for (auto& k : cs) sink += f(k.r1, k.r2, k.tof, Mmax, buf.data(), 2 * Mmax + 1);
            return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size(); });
    }
    if (sink == 1.234) std::printf("!");
}
