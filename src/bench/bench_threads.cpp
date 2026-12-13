// Multithreaded batch throughput of g-lam through the C API (glam_solve_batch).
// Usage: bench_threads <cases.bin> [max_threads]   -> solves per second for 1, 2, 4, ... threads
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>
#include "../../include/glam/glam_c.h"
int main(int argc, char** argv) {
    FILE* f = std::fopen(argv[1], "rb"); long long n; std::fread(&n, 8, 1, f);
    std::vector<double> r1(3 * n), r2(3 * n), tof(n);
    for (long long i = 0; i < n; ++i) { double r[8]; std::fread(r, 8, 8, f); std::memcpy(&r1[3 * i], r, 24); std::memcpy(&r2[3 * i], r + 3, 24); tof[i] = r[6]; }
    std::fclose(f);
    const int maxt = argc > 2 ? std::atoi(argv[2]) : (int)std::thread::hardware_concurrency();
    std::vector<double> v1(3 * n), v2(3 * n); std::vector<int> st(n);
    std::printf("threads   Msolves/s (zero-rev, %lld problems per call)\n", n);
    for (int t = 1; t <= maxt; t = (t * 2 > maxt && t != maxt) ? maxt : t * 2) {
        double best = 1e30;
        for (int rep = 0; rep < 3; ++rep) {
            auto t0 = std::chrono::steady_clock::now();
            glam_solve_batch((int)n, r1.data(), r2.data(), tof.data(), 1.0, 0, 0, 0, v1.data(), v2.data(), st.data(), t);
            best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        std::printf("%7d   %9.1f\n", t, n / best / 1e6);
    }
    std::vector<double> dz(42 * (n / 10));
    double best = 1e30;
    for (int rep = 0; rep < 3; ++rep) {
        auto t0 = std::chrono::steady_clock::now();
        glam_solve_sens_batch((int)(n / 10), r1.data(), r2.data(), tof.data(), 1.0, 0, 0, 0, 1, v1.data(), v2.data(), dz.data(), nullptr, st.data(), maxt);
        best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    std::printf("first-order sensitivities, %d threads: %.1f M/s\n", maxt, (n / 10) / best / 1e6);
}
