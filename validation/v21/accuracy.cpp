// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Accuracy of the C library on reference sets, and bit-for-bit agreement of its five ways to ask for the same solution:
// glam_solve, glam_solve_batch, glam_solve_rows (rows shuffled over all settings of the set), glam_solve_both and its batch.
//   accuracy <set>...     reads <set>.bin, <set>.ref.bin, <set>.cond.bin (docs/reproducing.md)
// Columns: median, 99th, 99.9th percentile and largest relative error of v1, v2; errors above 1e-8; errors above max(1e-8, 10 kappa);
// existence decided differently from the reference; other statuses; problems with any bit different between the five calls;
// errors above glam_error_estimate and the largest ratio of the two.
#include <glam/glam_c.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

using V = std::vector<double>;
static V load(const std::string& path, std::int64_t& n) {
    std::FILE* f = std::fopen(path.c_str(), "rb");
    n = 0;
    if (!f || std::fread(&n, 8, 1, f) != 1) { if (f) std::fclose(f); return {}; }
    std::fseek(f, 0, SEEK_END);
    V v((std::size_t)(std::ftell(f) - 8) / 8);
    std::fseek(f, 8, SEEK_SET);
    if (std::fread(v.data(), 8, v.size(), f) != v.size()) v.clear();
    std::fclose(f);
    return v;
}
static double rel(const double* a, const double* b) {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / std::hypot(b[0], b[1], b[2]);
}
int main(int argc, char** argv) {
    int bad_sets = 0;
    for (int a = 1; a < argc; ++a) {
        std::int64_t n, m;
        const std::string b = argv[a];
        const V d = load(b + ".bin", n), r = load(b + ".ref.bin", m), kap = load(b + ".cond.bin", m);
        if (!n || r.empty()) { std::printf("cannot read %s\n", b.c_str()); return 2; }
        const std::size_t N = (std::size_t)n, w = d.size() / N, R = w == 9 ? 14 : 7;
        const bool multi = w == 9;
        V r1(3 * N), r2(3 * N), t(N), one(N, 1.0);
        std::vector<int> M(N), cw(N, 0);
        for (std::size_t i = 0; i < N; ++i) {
            for (int q = 0; q < 3; ++q) { r1[3 * i + q] = d[w * i + q]; r2[3 * i + q] = d[w * i + 3 + q]; }
            t[i] = d[w * i + 6]; M[i] = multi ? (int)d[w * i + 8] : 0;
        }
        V s[2][2], sb[2][2];  // [branch][v1 or v2]
        std::vector<int> st[2];
        std::vector<char> diff(N, 0);
        const int nb = multi ? 2 : 1;
        for (int k = 0; k < nb; ++k) {
            const int br = k ? 1 : -1;
            for (auto& x : s[k]) x.assign(3 * N, 0);
            for (auto& x : sb[k]) x.assign(3 * N, 0);
            st[k].assign(N, -1);
            std::vector<int> st2(N, -1);
            for (std::size_t i = 0; i < N; ++i) st[k][i] = glam_solve(&r1[3 * i], &r2[3 * i], t[i], 1, 0, M[i], br, &s[k][0][3 * i], &s[k][1][3 * i]);
            for (std::size_t i = 0, j; i < N; i = j) {
                for (j = i; j < N && M[j] == M[i];) ++j;
                glam_solve_batch((int)(j - i), &r1[3 * i], &r2[3 * i], &t[i], 1, 0, M[i], br, &sb[k][0][3 * i], &sb[k][1][3 * i], &st2[i], 1);
            }
            for (std::size_t i = 0; i < N; ++i)
                diff[i] |= st[k][i] != st2[i] || (!st2[i] && (std::memcmp(&s[k][0][3 * i], &sb[k][0][3 * i], 24) || std::memcmp(&s[k][1][3 * i], &sb[k][1][3 * i], 24)));
        }
        {  // rows: both branches of every problem in random order
            std::vector<std::size_t> o(N * (std::size_t)nb);
            for (std::size_t i = 0; i < o.size(); ++i) o[i] = i;
            std::shuffle(o.begin(), o.end(), std::mt19937_64(7));
            const std::size_t K = o.size();
            V p1(3 * K), p2(3 * K), pt(K), mu(K, 1.0), q1(3 * K), q2(3 * K);
            std::vector<int> pM(K), pb(K), ps(K), pc(K, 0);
            for (std::size_t i = 0; i < K; ++i) {
                const std::size_t p = o[i] / (std::size_t)nb;
                std::memcpy(&p1[3 * i], &r1[3 * p], 24); std::memcpy(&p2[3 * i], &r2[3 * p], 24);
                pt[i] = t[p]; pM[i] = M[p]; pb[i] = o[i] % (std::size_t)nb ? 1 : -1;
            }
            glam_solve_rows((int)K, p1.data(), p2.data(), pt.data(), mu.data(), pc.data(), pM.data(), pb.data(), q1.data(), q2.data(), ps.data(), 3);
            for (std::size_t i = 0; i < K; ++i) {
                const std::size_t p = o[i] / (std::size_t)nb, k = o[i] % (std::size_t)nb;
                diff[p] |= ps[i] != st[k][p] || (!ps[i] && (std::memcmp(&q1[3 * i], &s[k][0][3 * p], 24) || std::memcmp(&q2[3 * i], &s[k][1][3 * p], 24)));
            }
        }
        if (multi) {
            V c[4];
            for (auto& x : c) x.assign(3 * N, 0);
            std::vector<int> sc(N);
            for (std::size_t i = 0, j; i < N; i = j) {
                for (j = i; j < N && M[j] == M[i];) ++j;
                glam_solve_both_batch((int)(j - i), &r1[3 * i], &r2[3 * i], &t[i], 1, 0, M[i], &c[0][3 * i], &c[1][3 * i], &c[2][3 * i], &c[3][3 * i], &sc[i], 1);
            }
            for (std::size_t i = 0; i < N; ++i) {
                double o[4][3];
                const int so = glam_solve_both(&r1[3 * i], &r2[3 * i], t[i], 1, 0, M[i], o[0], o[1], o[2], o[3]);
                diff[i] |= so != sc[i] || so != (st[0][i] ? st[0][i] : st[1][i]);
                for (int k = 0; k < 4 && !so; ++k) diff[i] |= std::memcmp(o[k], &c[k][3 * i], 24) || std::memcmp(o[k], &s[k / 2][k % 2][3 * i], 24);
            }
        }
        V e;
        long f8 = 0, fk = 0, ex = 0, other = 0, nd = 0, over = 0;
        double ratio = 0;
        for (std::size_t i = 0; i < N; ++i) {
            nd += diff[i];
            const double* q = &r[R * i];
            const bool has = !multi || q[0] > 0;
            for (int k = 0; k < nb; ++k) {
                if (st[k][i] > 1) ++other;
                if ((st[k][i] == 0) != has) { ++ex; continue; }
                if (!has) continue;
                const double* z = multi ? q + 1 + 6 * k : q;
                const double er = std::max(rel(&s[k][0][3 * i], z), rel(&s[k][1][3 * i], z + 3));
                e.push_back(er);
                double u1[3], u2[3], dz[42];
                const int br = k || !multi ? 1 : -1;
                if (glam_solve_sens(&r1[3 * i], &r2[3 * i], t[i], 1, 0, M[i], br, 1, u1, u2, dz, nullptr) == GLAM_OK) {
                    const double est = glam_error_estimate(&r1[3 * i], &r2[3 * i], t[i], &s[k][0][3 * i], &s[k][1][3 * i], dz);
                    over += !(er <= est);
                    if (er / est > ratio) ratio = er / est;
                }
                f8 += !(er < 1e-8); fk += !(er <= std::max(1e-8, kap.empty() ? 0.0 : 10 * kap[i]));
            }
        }
        std::sort(e.begin(), e.end());
        const auto at = [&](double f) { return e.empty() ? 0.0 : e[std::min(e.size() - 1, (std::size_t)((double)e.size() * f))]; };
        std::printf("%-24s med %.2e p99 %.1e p999 %.1e max %.1e >1e-8 %ld fail %ld exist %ld other %ld bits %ld above estimate %ld (largest ratio %.2f) /%zu\n",
                    b.substr(b.rfind('/') + 1).c_str(), at(.5), at(.99), at(.999), at(1), f8, fk, ex, other, nd, over, ratio, e.size());
        std::fflush(stdout);
        bad_sets += fk || ex || other || nd || over;
    }
    return bad_sets != 0;
}
