// Failure diagnostics for the root-cause study (docs/failure_analysis.md).
//   diag_fail branch <mrev cases>     semi-major axis of ivLam2's Ntilde = +M and -M solutions
//   diag_fail codes  <cases> <ref>    zero-rev: ivLam2 info-code histogram on failing cases,
//                                     Izzo NaN vs wrong-answer counts, Izzo iteration caps
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>
#include "paths.hpp"
#include "../baselines/izzo_lean.hpp"
extern "C" {
int c_ivlam_init(const char* path, int n);
void c_ivlam_singlen(const double*, const double*, double, int, int, double*, double*, int*);
}
static double sma(const double* r, const double* v) { const double R = std::hypot(r[0], r[1], r[2]); return 1.0 / (2.0 / R - (v[0] * v[0] + v[1] * v[1] + v[2] * v[2])); }
static double rel(const double* a, const double* b) { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]); }
int main(int argc, char** argv) {
    std::freopen(null_device(), "a", stderr);
    const char* t = ivlam_tree_path(); c_ivlam_init(t, (int)std::strlen(t));
    const std::string mode = argv[1];
    FILE* f = std::fopen(argv[2], "rb"); int64_t n; std::fread(&n, 8, 1, f);
    const int w = mode == "branch" ? 9 : 8;
    std::vector<double> c(w * n); std::fread(c.data(), 8, w * n, f); std::fclose(f);
    if (mode == "branch") {
        long pos_larger = 0, both = 0;
        for (long i = 0; i < n; ++i) {
            const double* k = &c[9 * i]; const int M = (int)k[8]; const int dir = k[7] > M_PI ? -1 : 1;
            double a1[3], a2[3], b1[3], b2[3]; int ia, ib;
            c_ivlam_singlen(k, k + 3, k[6], dir, M, a1, a2, &ia);
            c_ivlam_singlen(k, k + 3, k[6], dir, -M, b1, b2, &ib);
            if (ia < 0 || ib < 0 || ia == 5 || ib == 5) continue;
            ++both; pos_larger += sma(k, a1) > sma(k, b1);
        }
        std::printf("ivLam2: Ntilde=+M has the larger semi-major axis in %ld of %ld cases\n", pos_larger, both);
        return 0;
    }
    f = std::fopen(argv[3], "rb"); std::fread(&n, 8, 1, f); std::vector<double> r(7 * n); std::fread(r.data(), 8, 7 * n, f); std::fclose(f);
    std::map<int, long> codes; long iz_nan = 0, iz_wrong = 0, iz_cap = 0, iv_fail = 0;
    for (long i = 0; i < n; ++i) {
        const double* k = &c[8 * i]; const double* R = &r[7 * i];
        double v1[3], v2[3]; int info;
        c_ivlam_singlen(k, k + 3, k[6], k[7] > M_PI ? -1 : 1, 0, v1, v2, &info);
        const double e = std::fmax(rel(v1, R), rel(v2, R + 3));
        if (info < 0 || !(e < 1e-8)) { ++iv_fail; ++codes[info]; }
        const unsigned it = izzo_lean::solve0(k, k + 3, k[6], 1.0, false, v1, v2);
        const double ez = std::fmax(rel(v1, R), rel(v2, R + 3));
        if (!std::isfinite(ez)) ++iz_nan; else if (!(ez < 1e-8)) ++iz_wrong;
        if (it >= 15) ++iz_cap;
    }
    std::printf("%s: ivLam2 failures %ld; info codes:", argv[2], iv_fail);
    for (auto& [kk, v] : codes) std::printf(" %d:%ld", kk, v);
    std::printf("\n  izzo: NaN %ld, wrong answer %ld, hit 15-iteration cap %ld\n", iz_nan, iz_wrong, iz_cap);
}
