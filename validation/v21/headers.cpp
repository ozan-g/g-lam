// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The C++ headers with glam::tables must return the bits of the C library, whose accuracy accuracy.cpp measures: glam::solve,
// solve_batch and solve_all on every problem of the sets.
//   headers <set>...     reads <set>.bin
#include <glam/glam_c.h>
#include <glam/lambert.hpp>

#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (!glam::uses_tables()) { std::puts("no tables here"); return 2; }
    long bad = 0, solved = 0, sets = 0;
    for (int a = 1; a < argc; ++a) {
        std::FILE* f = std::fopen((std::string(argv[a]) + ".bin").c_str(), "rb");
        std::int64_t n = 0;
        if (!f || std::fread(&n, 8, 1, f) != 1 || n < 1) { std::printf("cannot read %s\n", argv[a]); return 2; }
        std::fseek(f, 0, SEEK_END);
        std::vector<double> d((std::size_t)(std::ftell(f) - 8) / 8);
        std::fseek(f, 8, SEEK_SET);
        if (std::fread(d.data(), 8, d.size(), f) != d.size()) return 2;
        std::fclose(f);
        const std::size_t N = (std::size_t)n, w = d.size() / N;
        ++sets;
        for (std::size_t i = 0; i < N; ++i) {
            const double *p = &d[w * i], *q = p + 3;
            const int M = w == 9 ? (int)p[8] : 0;
            for (int b = M ? -1 : 1; b <= 1; b += 2) {
                double c1[3] = {}, c2[3] = {}, h1[3] = {}, h2[3] = {}, g1[3] = {}, g2[3] = {};
                glam::Options o;
                o.revolutions = M;
                o.branch = b < 0 ? glam::Branch::short_period : glam::Branch::long_period;
                glam::Status sb;
                const int sc = glam_solve(p, q, p[6], 1, 0, M, b, c1, c2), sh = (int)glam::solve(p, q, p[6], 1, o, h1, h2);
                glam::solve_batch(1, p, q, &p[6], 1, o, g1, g2, &sb, 1);
                bad += sc != sh || sc != (int)sb || std::memcmp(c1, h1, 24) || std::memcmp(c2, h2, 24) || std::memcmp(c1, g1, 24) || std::memcmp(c2, g2, 24);
                solved += sc == 0;
            }
            if (i % 16 == 0 && M <= 20) {
                double v1[123], v2[123];
                int Ms[41], br[41];
                const int k = glam_solve_all(p, q, p[6], 1, 0, M, 41, v1, v2, Ms, br);
                const glam::SolutionSet s = glam::solve_all({p[0], p[1], p[2]}, {q[0], q[1], q[2]}, p[6], 1, M);
                bool same = k < 0 ? (int)s.status == -k : s.status == glam::Status::ok && (int)s.solutions.size() == k;
                for (int j = 0; same && j < k; ++j) {
                    const glam::Result& r = s.solutions[(std::size_t)j];
                    same = r.revolutions == Ms[j] && (int)r.branch == br[j] && !std::memcmp(r.v1.data(), v1 + 3 * j, 24) && !std::memcmp(r.v2.data(), v2 + 3 * j, 24);
                }
                bad += !same;
            }
        }
    }
    std::printf("%ld sets, %ld solutions, %ld differences\n", sets, solved, bad);
    return bad != 0;
}
