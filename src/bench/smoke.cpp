// Smoke test: run every baseline on the same random zero-rev cases and check
// each against the independent propagator.
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include "cases.hpp"
#include "kepler.hpp"
#include "../baselines/izzo_lean.hpp"

extern "C" {
int c_ivlam_init(const char* path, int n);
void c_ivlam_singlen(const double* r1, const double* r2, double tof, int dir, int ntilde, double* v1, double* v2, int* info);
void c_fat_izzo(const double* r1, const double* r2, double tof, int long_way, double* v1, double* v2, int* ok);
void c_fat_gooding(const double* r1, const double* r2, double tof, int long_way, double* v1, double* v2, int* ok);
void c_fat_arora(const double* r1, const double* r2, double tof, int long_way, double* v1, double* v2);
}

static double pos_err(const Case& k, const double v1[3]) {
    double r[3], v[3];
    if (!kepler::propagate(k.r1, v1, k.tof, r, v)) return INFINITY;
    const double d = std::sqrt((r[0] - k.r2[0]) * (r[0] - k.r2[0]) + (r[1] - k.r2[1]) * (r[1] - k.r2[1]) + (r[2] - k.r2[2]) * (r[2] - k.r2[2]));
    const double n = std::sqrt(k.r2[0] * k.r2[0] + k.r2[1] * k.r2[1] + k.r2[2] * k.r2[2]);
    return std::isfinite(d) ? d / n : INFINITY;
}

int main(int argc, char** argv) {
    const char* tree = argc > 1 ? argv[1] : "ivLamTree.bin";
    const size_t n = argc > 2 ? std::stoul(argv[2]) : 20000;
    if (int info = c_ivlam_init(tree, (int)strlen(tree)); info != 0) { std::printf("ivLam init failed %d\n", info); return 1; }
    auto cases = make_cases(n, 12345);
    const char* names[] = {"izzo_lean", "ivlam2", "fat_izzo", "fat_gooding", "fat_arora"};
    for (int s = 0; s < 5; ++s) {
        std::vector<double> errs; size_t bad = 0;
        for (auto& k : cases) {
            double v1[3] = {NAN, NAN, NAN}, v2[3];
            const int lw = k.theta > M_PI;
            int st = 1;
            switch (s) {
                case 0: st = izzo_lean::solve0(k.r1, k.r2, k.tof, 1.0, false, v1, v2) > 0; break;
                case 1: { int info; c_ivlam_singlen(k.r1, k.r2, k.tof, lw ? -1 : 1, 0, v1, v2, &info); st = info >= 0; } break;
                case 2: c_fat_izzo(k.r1, k.r2, k.tof, lw, v1, v2, &st); break;
                case 3: c_fat_gooding(k.r1, k.r2, k.tof, lw, v1, v2, &st); break;
                case 4: c_fat_arora(k.r1, k.r2, k.tof, lw, v1, v2); break;
            }
            const double e = st ? pos_err(k, v1) : INFINITY;
            if (!(e < 1e-8)) ++bad;
            errs.push_back(std::isfinite(e) ? e : 1.0);
        }
        std::sort(errs.begin(), errs.end());
        std::printf("%-12s median %.2e  p99 %.2e  p99.99 %.2e  max %.2e  fails(>1e-8) %zu / %zu\n", names[s],
                    errs[errs.size() / 2], errs[errs.size() * 99 / 100], errs[std::min(errs.size() - 1, errs.size() * 9999 / 10000)], errs.back(), bad, n);
    }
}
