// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Time per problem of the C++ headers: glam::solve one at a time, and glam::solve_batch on one thread; best of the repeats.
// Compile it twice, plain and with -DGLAM_USE_TABLES plus libglam_tables.a (docs/install.md), and compare on a quiet machine.
//   headers_timing <set.bin>...
#include <glam/lambert.hpp>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

static double now() { return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int main(int argc, char** argv) {
    for (int a = 1; a < argc; ++a) {
        std::FILE* f = std::fopen(argv[a], "rb");
        std::int64_t n = 0;
        if (!f || std::fread(&n, 8, 1, f) != 1 || n < 1) { std::printf("cannot read %s\n", argv[a]); return 2; }
        std::fseek(f, 0, SEEK_END);
        std::vector<double> d((std::size_t)(std::ftell(f) - 8) / 8);
        std::fseek(f, 8, SEEK_SET);
        if (std::fread(d.data(), 8, d.size(), f) != d.size()) return 2;
        std::fclose(f);
        const std::size_t N = (std::size_t)n, w = d.size() / N;
        std::vector<double> r1(3 * N), r2(3 * N), t(N), v1(3 * N), v2(3 * N);
        std::vector<glam::Status> s(N);
        glam::Options o;
        o.revolutions = w == 9 ? (int)d[8] : 0;  // sets with one M
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t q = 0; q < 3; ++q) { r1[3 * i + q] = d[w * i + q]; r2[3 * i + q] = d[w * i + 3 + q]; }
            t[i] = d[w * i + 6];
        }
        double one = 1e99, batch = 1e99;
        for (std::size_t k = 0; k < std::max<std::size_t>(5, 3000000 / N); ++k) {
            const double t0 = now();
            for (std::size_t i = 0; i < N; ++i) s[i] = glam::solve(&r1[3 * i], &r2[3 * i], t[i], 1, o, &v1[3 * i], &v2[3 * i]);
            const double t1 = now();
            glam::solve_batch(N, r1.data(), r2.data(), t.data(), 1, o, v1.data(), v2.data(), s.data(), 1);
            const double t2 = now();
            one = std::min(one, (t1 - t0) / (double)N);
            batch = std::min(batch, (t2 - t1) / (double)N);
        }
        std::printf("%-22s M %d  tables %-3s  single %6.1f ns  batch %6.1f ns\n", argv[a], o.revolutions, glam::uses_tables() ? "on" : "off", one, batch);
    }
}
