// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Builds of the g-lam C library, each without one component, on the same problems through the same public functions.
//   bench time <repeats> <dir> <variant,...> <set.bin>...     nanoseconds per call: set,variant,kind,fastest,median
//   bench acc  0         <dir> <variant,...> <set>...         set,variant,acc,median,p99.9,max,above 1e-8,above max(1e-8, 10 kappa),wrong existence,n
//   bench all  <repeats> <dir> <variant,...> <set.bin>        glam_solve_all for up to 10, 100, 1000 revolutions
// kinds: single (glam_solve), batch (glam_solve_batch, one thread). The libraries take turns in each repeat.
#include <dlfcn.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

using D = const double*;
using V = std::vector<double>;
struct Lib {
    std::string name;
    int (*one)(D, D, double, double, int, int, int, double*, double*);
    int (*batch)(int, D, D, D, double, int, int, int, double*, double*, int*, int);
    int (*all)(D, D, double, double, int, int, int, double*, double*, int*, int*);
};
static V load(const std::string& p, std::size_t& n) {
    std::FILE* f = std::fopen(p.c_str(), "rb");
    std::int64_t m = 0;
    n = 0;
    if (!f || std::fread(&m, 8, 1, f) != 1) return {};
    std::fseek(f, 0, SEEK_END);
    V v((std::size_t)(std::ftell(f) - 8) / 8);
    std::fseek(f, 8, SEEK_SET);
    if (std::fread(v.data(), 8, v.size(), f) != v.size()) v.clear();
    std::fclose(f);
    n = (std::size_t)m;
    return v;
}
static double rel(D a, D b) { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]); }
template <class F> static double clock_ns(F&& f) {
    const auto t = std::chrono::steady_clock::now();
    f();
    return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t).count();
}
int main(int argc, char** argv) {
    if (argc < 6) return 2;
    const std::string mode = argv[1], dir = argv[3];
    const int rep = std::atoi(argv[2]);
    std::vector<Lib> L;
    std::stringstream names(argv[4]);
    for (std::string s; std::getline(names, s, ',');) {
        void* h = nullptr;
        for (const char* e : {".dylib", ".so"}) if (!h) h = dlopen((dir + "/" + s + e).c_str(), RTLD_NOW | RTLD_LOCAL);
        if (!h) { std::printf("%s\n", dlerror()); return 2; }
        Lib l{s, nullptr, nullptr, nullptr};
        l.one = (decltype(l.one))dlsym(h, "glam_solve");
        l.batch = (decltype(l.batch))dlsym(h, "glam_solve_batch");
        l.all = (decltype(l.all))dlsym(h, "glam_solve_all");
        L.push_back(l);
    }
    const auto put = [](const std::string& set, const Lib& l, const std::string& kind, V& t) {
        std::sort(t.begin(), t.end());
        std::printf("%s,%s,%s,%.2f,%.2f\n", set.c_str(), l.name.c_str(), kind.c_str(), t[0], t[t.size() / 2]);
    };
    for (int a = 5; a < argc; ++a) {
        std::string set = argv[a];
        std::size_t N, m;
        const V d = load(mode == "acc" ? set + ".bin" : set, N);
        if (!N) { std::fprintf(stderr, "cannot read %s\n", argv[a]); return 2; }
        const std::size_t w = d.size() / N;
        const bool multi = w == 9;
        V r1(3 * N), r2(3 * N), t(N), o1(3 * N), o2(3 * N);
        std::vector<int> M(N), st(N);
        for (std::size_t i = 0; i < N; ++i) {
            std::memcpy(&r1[3 * i], &d[w * i], 24); std::memcpy(&r2[3 * i], &d[w * i + 3], 24);
            t[i] = d[w * i + 6]; M[i] = multi ? (int)d[w * i + 8] : 0;
        }
        const std::string path = set;
        set = set.substr(set.rfind('/') + 1);
        if (mode != "acc") set = set.substr(0, set.size() - 4);
        if (mode == "acc") {
            const V r = load(path + ".ref.bin", m), kap = load(path + ".cond.bin", m);
            const std::size_t R = multi ? 14 : 7;
            for (const Lib& l : L) {
                V e;
                long f8 = 0, fk = 0, ex = 0;
                for (std::size_t i = 0; i < N; ++i) {
                    D q = &r[R * i];
                    const bool has = !multi || q[0] > 0;
                    for (int k = 0; k < (multi ? 2 : 1); ++k) {
                        double x[3], y[3];
                        const bool ok = l.one(&r1[3 * i], &r2[3 * i], t[i], 1, 0, M[i], multi && !k ? -1 : 1, x, y) == 0;
                        if (ok != has) ++ex;
                        if (!has) continue;
                        D z = multi ? q + 1 + 6 * k : q;
                        double er = ok ? std::max(rel(x, z), rel(y, z + 3)) : INFINITY;
                        if (std::isnan(er)) er = INFINITY;
                        e.push_back(er);
                        f8 += !(er < 1e-8); fk += !(er <= std::max(1e-8, kap.empty() ? 0.0 : 10 * kap[i]));
                    }
                }
                std::sort(e.begin(), e.end());
                const auto at = [&](double f) { return e.empty() ? 0.0 : e[std::min(e.size() - 1, (std::size_t)(f * (double)e.size()))]; };
                std::printf("%s,%s,acc,%.2e,%.2e,%.2e,%ld,%ld,%ld,%zu\n", set.c_str(), l.name.c_str(), at(.5), at(.999), at(1), f8, fk, ex, e.size());
            }
        } else if (mode == "time") {
            std::vector<V> s(L.size()), b(L.size());
            for (int r = 0; r <= rep; ++r)
                for (std::size_t q = 0; q < L.size(); ++q) {
                    const std::size_t k = (q + (std::size_t)r) % L.size();
                    const double x = clock_ns([&] { for (std::size_t i = 0; i < N; ++i) st[i] = L[k].one(&r1[3 * i], &r2[3 * i], t[i], 1, 0, M[0], 1, &o1[3 * i], &o2[3 * i]); });
                    const double y = clock_ns([&] { L[k].batch((int)N, r1.data(), r2.data(), t.data(), 1, 0, M[0], 1, o1.data(), o2.data(), st.data(), 1); });
                    if (r) { s[k].push_back(x / (double)N); b[k].push_back(y / (double)N); }
                }
            for (std::size_t k = 0; k < L.size(); ++k) { put(set, L[k], "single", s[k]); put(set, L[k], "batch", b[k]); }
        } else {
            for (const int Mmax : {10, 100, 1000}) {
                V x(3 * 4096), y(3 * 4096);
                std::vector<int> ms(4096), br(4096);
                std::vector<V> s(L.size());
                std::vector<long> count(L.size());
                for (int r = 0; r <= rep; ++r)
                    for (std::size_t k = 0; k < L.size(); ++k) {
                        long c = 0;
                        const double z = clock_ns([&] { for (std::size_t i = 0; i < N; ++i) c += L[k].all(&r1[3 * i], &r2[3 * i], t[i], 1, 0, Mmax, 4096, x.data(), y.data(), ms.data(), br.data()); });
                        count[k] = c;
                        if (r) s[k].push_back(z / (double)N);
                    }
                for (std::size_t k = 0; k < L.size(); ++k) put(set, L[k], "all" + std::to_string(Mmax) + "," + std::to_string(count[k]), s[k]);
            }
        }
        std::fflush(stdout);
    }
}
