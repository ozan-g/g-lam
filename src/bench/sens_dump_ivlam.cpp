// Same output format as validation/sens_dump.cpp, but derivatives from ivLam2 (zero-rev and multi-rev).
#include <cstdio>
#include "paths.hpp"
#include <cstring>
#include <cmath>
extern "C" {
int c_ivlam_init(const char* path, int n);
void c_ivlam_derivs(const double*, const double*, double, int, int, int, double*, double*, double*, double*, int*);
}
static const char* kTree = ivlam_tree_path();
int main() {
    std::freopen(null_device(), "w", stderr);
    FILE* out = stdout;
    c_ivlam_init(kTree, (int)std::strlen(kTree));
    double r1[3], r2[3], tof; int M, br;
    char line[1024];
    while (std::fgets(line, sizeof line, stdin)) {
        if (std::sscanf(line, "%lf %lf %lf %lf %lf %lf %lf %d %d", r1, r1 + 1, r1 + 2, r2, r2 + 1, r2 + 2, &tof, &M, &br) != 9) continue;
        const double hz = r1[0] * r2[1] - r1[1] * r2[0];
        const int dir = hz >= 0 ? 1 : -1;          // prograde about +z
        // ivLam Ntilde > 0 is the right root x > x_M, the long-period solution (see bench_mrev 'swapped')
        const int ntilde = M == 0 ? 0 : (br < 0 ? -M : M);
        double v1[3], v2[3], dz[42], d2z[294]; int info;
        c_ivlam_derivs(r1, r2, tof, dir, ntilde, 1, v1, v2, dz, d2z, &info);
        std::fprintf(out, "%d", info >= 0 ? 1 : 0);
        for (double q : v1) std::fprintf(out, " %.17g", q);
        for (double q : v2) std::fprintf(out, " %.17g", q);
        for (int j = 0; j < 6; ++j) for (int i = 0; i < 7; ++i) std::fprintf(out, " %.17g", dz[j * 7 + i]);
        for (int j = 0; j < 6; ++j) for (int i = 0; i < 7; ++i) for (int k = 0; k < 7; ++k) std::fprintf(out, " %.17g", d2z[(j * 7 + k) * 7 + i]);
        std::fprintf(out, "\n");
    }
}
