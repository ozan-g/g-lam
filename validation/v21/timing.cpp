// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Time per solution of g-lam C libraries, called in the same way through their public functions, one thread.
//   timing <repeats> <libglam A> <libglam B> <set.bin>...     B may be the same file as A
// Every figure is the fastest of the repeats, per solution; A and B take turns. On macOS the figures
// are CPU cycles of this process, which neither other programs nor the clock frequency change much; elsewhere nanoseconds. "both" counts two solutions per problem.
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
static void* dlopen(const char* p, int) { return (void*)LoadLibraryA(p); }
static const char* dlerror() { return "cannot load the library"; }
static void* dlsym(void* h, const char* n) { return (void*)GetProcAddress((HMODULE)h, n); }
#define RTLD_NOW 0
#define RTLD_LOCAL 0
#else
#include <dlfcn.h>
#endif
#ifdef __APPLE__
#include <libproc.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using D = const double*;
struct Lib {
    int (*one)(D, D, double, double, int, int, int, double*, double*);
    int (*batch)(int, D, D, D, double, int, int, int, double*, double*, int*, int);
    int (*rows)(int, D, D, D, D, const int*, const int*, const int*, double*, double*, int*, int);
    int (*both)(D, D, double, double, int, int, double*, double*, double*, double*);
    int (*bothb)(int, D, D, D, double, int, int, double*, double*, double*, double*, int*, int);
};
static double now() {
#ifdef __APPLE__
    rusage_info_v4 u;
    proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&u);
    return (double)u.ri_cycles;
#else
    return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now().time_since_epoch()).count();
#endif
}
template <class F> static void get(void* h, const char* name, F& f) { f = (F)dlsym(h, name); }
static Lib open_lib(const char* path) {
    void* h = dlopen(path, RTLD_NOW | RTLD_LOCAL);
    if (!h) { std::printf("%s\n", dlerror()); std::exit(2); }
    Lib l;
    get(h, "glam_solve", l.one); get(h, "glam_solve_batch", l.batch); get(h, "glam_solve_rows", l.rows);
    get(h, "glam_solve_both", l.both); get(h, "glam_solve_both_batch", l.bothb);
    return l;
}
int main(int argc, char** argv) {
    if (argc < 5) return 2;
    const int rep = std::atoi(argv[1]);
    const Lib lib[2] = {open_lib(argv[2]), open_lib(argv[3])};
    std::printf("%-14s %2s | %8s %8s %8s %8s %8s | %8s %8s %8s %8s %8s\n", "set", "M", "A single", "batch", "rows", "both", "both bat", "B single", "batch", "rows", "both", "both bat");
    for (int a = 4; a < argc; ++a) {
        std::FILE* f = std::fopen(argv[a], "rb");
        std::int64_t n64 = 0;
        if (!f || std::fread(&n64, 8, 1, f) != 1) return 2;
        std::fseek(f, 0, SEEK_END);
        const std::size_t N = (std::size_t)n64, w = (std::size_t)(std::ftell(f) - 8) / 8 / N;
        std::vector<double> d(w * N), r1(3 * N), r2(3 * N), t(N), mu(N, 1.0), o1(3 * N), o2(3 * N), o3(3 * N), o4(3 * N);
        std::fseek(f, 8, SEEK_SET);
        if (std::fread(d.data(), 8, d.size(), f) != d.size()) return 2;
        std::fclose(f);
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t q = 0; q < 3; ++q) { r1[3 * i + q] = d[w * i + q]; r2[3 * i + q] = d[w * i + 3 + q]; }
            t[i] = d[w * i + 6];
        }
        const int n = (int)N, M = w == 9 ? (int)d[8] : 0;
        std::vector<int> st(N), Ms(N, M);
        std::vector<double> T[2][5];
        for (int r = 0; r < rep; ++r)
            for (int q = 0; q < 2; ++q) {
                const Lib& l = lib[(q + r) & 1];
                auto& out = T[(q + r) & 1];
                const auto run = [&](int k, int per, auto&& g) {
                    const double s = now();
                    g();
                    out[k].push_back((now() - s) / (double)N / per);
                };
                run(0, 1, [&] { for (std::size_t i = 0; i < N; ++i) st[i] = l.one(&r1[3 * i], &r2[3 * i], t[i], 1, 0, M, 1, &o1[3 * i], &o2[3 * i]); });
                run(1, 1, [&] { l.batch(n, r1.data(), r2.data(), t.data(), 1, 0, M, 1, o1.data(), o2.data(), st.data(), 1); });
                if (l.rows) run(2, 1, [&] { l.rows(n, r1.data(), r2.data(), t.data(), mu.data(), nullptr, Ms.data(), nullptr, o1.data(), o2.data(), st.data(), 1); });
                if (l.both && M) run(3, 2, [&] { for (std::size_t i = 0; i < N; ++i) st[i] = l.both(&r1[3 * i], &r2[3 * i], t[i], 1, 0, M, &o1[3 * i], &o2[3 * i], &o3[3 * i], &o4[3 * i]); });
                if (l.bothb && M) run(4, 2, [&] { l.bothb(n, r1.data(), r2.data(), t.data(), 1, 0, M, o1.data(), o2.data(), o3.data(), o4.data(), st.data(), 1); });
            }
        const std::string name = argv[a];
        const std::size_t p = name.rfind('/') + 1;
        std::printf("%-14s %2d |", name.substr(p, name.size() - p - 4).c_str(), M);
        for (int q = 0; q < 2; ++q) {
            for (auto& v : T[q]) {
                if (v.empty()) { std::printf(" %8s", "-"); continue; }
                std::sort(v.begin(), v.end());
                std::printf(" %8.1f", v[0]);
            }
            if (!q) std::printf(" |");
        }
        std::printf("\n");
        std::fflush(stdout);
    }
}
