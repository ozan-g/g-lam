// Multi-rev benchmark: bench_mrev acc <cases> <ref> | bench_mrev time <cases> [reps]
// Case record: 9 doubles {r1, r2, tof, theta, M}. Ref record: 14 doubles {exists, v1L, v2L, v1S, v2S, dT}.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include "paths.hpp"
#include <cstring>
#include <string>
#include <vector>
#include "../baselines/izzo_lean.hpp"
#include "../../include/glam/glam.hpp"
#include "../baselines/gooding_full.hpp"
#include "../baselines/classic.hpp"

extern "C" {
int c_ivlam_init(const char* path, int n);
void c_ivlam_both(const double*, const double*, double, int, int, double*, double*, double*, double*, int*);
void c_fat_izzo_m(const double*, const double*, double, int, int, double*, double*, double*, double*, int*);
void c_fat_gooding_m(const double*, const double*, double, int, int, double*, double*, double*, double*, int*);
}
static const char* kTree = ivlam_tree_path();

struct C9 { double r1[3], r2[3], tof, theta; int M; };
// out: [0..5] = left root x < x_M (short-period) (v1,v2), [6..11] = right root (long-period). returns true if solutions found
using Fn = bool (*)(const C9&, double out[12]);
static bool f_fast(const C9& k, double o[12]) { return glam::solveM(k.r1, k.r2, k.tof, 1, false, k.M, o, o + 3, o + 6, o + 9) == 2; }
static bool f_izzo(const C9& k, double o[12]) { return izzo_lean::solveM(k.r1, k.r2, k.tof, 1, false, k.M, o, o + 3, o + 6, o + 9) == 2; }
static bool f_ivlam(const C9& k, double o[12]) {
    int info; c_ivlam_both(k.r1, k.r2, k.tof, k.theta > M_PI ? -1 : 1, k.M, o, o + 3, o + 6, o + 9, &info); return info >= 0 && info != 5;
}
static bool f_fizzo(const C9& k, double o[12]) { int ok; c_fat_izzo_m(k.r1, k.r2, k.tof, k.theta > M_PI, k.M, o, o + 3, o + 6, o + 9, &ok); return ok; }
static bool f_fgood(const C9& k, double o[12]) { int ok; c_fat_gooding_m(k.r1, k.r2, k.tof, k.theta > M_PI, k.M, o, o + 3, o + 6, o + 9, &ok); return ok; }
static bool f_gcpp(const C9& k, double o[12]) {
    double a[2][3], b[2][3];
    if (gooding_full::solve(k.r1, k.r2, k.tof, 1.0, k.M, a, b) != 2) return false;
    for (int j = 0; j < 3; ++j) { o[j] = a[0][j]; o[3 + j] = b[0][j]; o[6 + j] = a[1][j]; o[9 + j] = b[1][j]; }
    return true;
}
// McElreath et al. (2025): its API returns one branch per call (low/high path), so both solutions take two
// calls, each of which locates the minimum-time point again (as a user of that API would).
static bool f_mcel(const C9& k, double o[12]) {
    return classic::mcelreath::solve(k.r1, k.r2, k.tof, 1.0, k.M, true, o, o + 3) &&
           classic::mcelreath::solve(k.r1, k.r2, k.tof, 1.0, k.M, false, o + 6, o + 9);
}
struct S { const char* name; Fn fn; };
static const S kS[] = {{"g-lam", f_fast}, {"izzo_lean", f_izzo}, {"ivlam2", f_ivlam}, {"gooding_cpp", f_gcpp}, {"fat_izzo*", f_fizzo}, {"fat_gooding*", f_fgood}, {"mcelreath", f_mcel}};

static std::vector<C9> load(const char* p) {
    FILE* f = std::fopen(p, "rb"); int64_t n; std::fread(&n, 8, 1, f);
    std::vector<C9> v(n);
    for (auto& k : v) { double r[9]; std::fread(r, 8, 9, f); std::memcpy(k.r1, r, 24); std::memcpy(k.r2, r + 3, 24); k.tof = r[6]; k.theta = r[7]; k.M = (int)r[8]; }
    std::fclose(f); return v;
}
static double rel(const double* a, const double* b) { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]); }

int main(int argc, char** argv) {
    std::freopen(null_device(), "a", stderr);
    c_ivlam_init(kTree, (int)std::strlen(kTree));
    auto cs = load(argv[2]);
    if (std::string(argv[1]) == "acc") {
        FILE* f = std::fopen(argv[3], "rb"); int64_t n; std::fread(&n, 8, 1, f);
        std::vector<std::array<double, 14>> ref(n); std::fread(ref.data(), 8, 14 * n, f); std::fclose(f);
        std::printf("%-13s %10s %10s %10s %10s %7s %7s %7s\n", "solver", "median", "p99", "p99.9", "max", "fails", "swapped", "exist?");
        for (auto& s : kS) {
            if (s.name[std::strlen(s.name) - 1] == '*' && cs[0].M > 1000) continue;  // toolkit wrappers solve all revs 0..M
            std::vector<double> e; size_t fails = 0, swapped = 0, exist_wrong = 0;
            for (size_t i = 0; i < cs.size(); ++i) {
                double o[12]; std::fill(o, o + 12, NAN);
                const bool ok = s.fn(cs[i], o);
                const bool ex = ref[i][0] > 0;
                if (ok != ex) { ++exist_wrong; if (ex) { ++fails; e.push_back(INFINITY); } continue; }
                if (!ex) continue;
                const double* R = ref[i].data() + 1;
                double eA = std::max({rel(o, R), rel(o + 3, R + 3), rel(o + 6, R + 6), rel(o + 9, R + 9)});
                double eB = std::max({rel(o, R + 6), rel(o + 3, R + 9), rel(o + 6, R), rel(o + 9, R + 3)});  // branches swapped
                if (eB < eA) { ++swapped; eA = eB; }
                if (!std::isfinite(eA)) eA = INFINITY;
                if (!(eA < 1e-8)) ++fails;
                e.push_back(eA);
            }
            std::sort(e.begin(), e.end());
            auto q = [&](double p) { return e.empty() ? NAN : e[std::min(e.size() - 1, (size_t)(p * e.size()))]; };
            std::printf("%-13s %10.2e %10.2e %10.2e %10.2e %7zu %7zu %7zu\n", s.name, q(.5), q(.99), q(.999), e.empty() ? NAN : e.back(), fails, swapped, exist_wrong);
        }
    } else {
        const int reps = argc > 3 ? std::atoi(argv[3]) : 5;
        std::vector<std::vector<double>> t(std::size(kS));
        double sink = 0;
        for (int r = 0; r <= reps; ++r)
            for (size_t si = 0; si < std::size(kS); ++si) {
                if (kS[si].name[std::strlen(kS[si].name) - 1] == '*' && cs[0].M > 1000) { if (r) t[si].push_back(NAN); continue; }
                auto t0 = std::chrono::steady_clock::now();
                for (auto& k : cs) { double o[12]; if (kS[si].fn(k, o)) sink += o[0] + o[6]; }
                if (r) t[si].push_back(std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / cs.size());
            }
        std::printf("%-13s %10s %10s  (ns per call returning both M-rev solutions, %zu cases)\n", "solver", "min", "median", cs.size());
        for (size_t si = 0; si < std::size(kS); ++si) { std::sort(t[si].begin(), t[si].end()); std::printf("%-13s %10.1f %10.1f\n", kS[si].name, t[si][0], t[si][t[si].size() / 2]); }
        std::fprintf(stdout, "%s", sink == 12345.678 ? "!" : "");
    }
}
