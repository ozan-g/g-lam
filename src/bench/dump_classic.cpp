// Per-case relative errors of the classic ports vs a reference (CSV: case,solver,err), for the
// fidelity check against the original lamberthub Python (validation/fidelity_lamberthub.py).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>
#include "cases.hpp"
#include "../baselines/classic.hpp"
int main(int argc, char** argv) {
    FILE* f = std::fopen(argv[1], "rb"); int64_t n; std::fread(&n, 8, 1, f);
    std::vector<double> c(8 * n); std::fread(c.data(), 8, 8 * n, f); std::fclose(f);
    f = std::fopen(argv[2], "rb"); std::fread(&n, 8, 1, f);
    std::vector<double> r(7 * n); std::fread(r.data(), 8, 7 * n, f); std::fclose(f);
    const long k = argc > 3 ? std::atol(argv[3]) : n;
    auto rel = [](const double* a, const double* b) { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]); };
    for (long i = 0; i < k && i < n; ++i) {
        const double *r1 = &c[8 * i], *r2 = &c[8 * i + 3]; const double tof = c[8 * i + 6]; const double* R = &r[7 * i];
        for (int s = 0; s < 5; ++s) {
            double v1[3] = {NAN, NAN, NAN}, v2[3] = {NAN, NAN, NAN}; int it = -1, ok = 0;
            if (s == 0) ok = classic::vallado::solve(r1, r2, tof, 1, v1, v2, 1e-14, 100, &it);
            if (s == 1) ok = classic::vallado::battin(r1, r2, tof, 1, v1, v2, &it);
            if (s == 2) ok = classic::avanzini::solve(r1, r2, tof, 1, v1, v2, 0, 1e-14, 100, &it);
            if (s == 3) ok = classic::gauss::solve(r1, r2, tof, 1, v1, v2, 1e-14, 250, &it);
            if (s == 4) ok = classic::mcelreath::solve(r1, r2, tof, 1, 0, true, v1, v2, 0, 1e-14, 35, &it);
            const double e = ok ? std::fmax(rel(v1, R), rel(v2, R + 3)) : INFINITY;
            static const char* nm[] = {"vallado", "battin", "avanzini", "gauss", "mcelreath"};
            std::printf("%ld,%s,%.3e,%d\n", i, nm[s], e, it);
        }
    }
}
