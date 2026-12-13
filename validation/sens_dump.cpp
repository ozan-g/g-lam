// Reads lines "r1x r1y r1z r2x r2y r2z tof M branch" and prints v1, v2, dz (6x7) and d2z (6x7x7).
#include <cstdio>
#include "../include/glam/sens.hpp"
int main() {
    double r1[3], r2[3], tof; int M, br;
    while (std::scanf("%lf %lf %lf %lf %lf %lf %lf %d %d", r1, r1 + 1, r1 + 2, r2, r2 + 1, r2 + 2, &tof, &M, &br) == 9) {
        double v1[3], v2[3], dz[6][7], d2z[294];
        const int ok = glam::solve_sens(r1, r2, tof, 1.0, false, M, br, v1, v2, dz, d2z);
        std::printf("%d", ok);
        for (double q : v1) std::printf(" %.17g", q);
        for (double q : v2) std::printf(" %.17g", q);
        for (auto& row : dz) for (double q : row) std::printf(" %.17g", q);
        for (double q : d2z) std::printf(" %.17g", q);
        std::printf("\n");
    }
}
