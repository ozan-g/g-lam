// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Problems on the two sides of every boundary of the tables of src/glam_direct.cpp, found with the lookup code itself: the time of
// flight (or the transfer angle) is bisected until the two problems differ by one unit in the last place, or as little as r2 allows.
//   c++ -std=c++17 -O2 -ffp-contract=off -DGLAM_TABLE_DIR='"src/direct"' validation/v21/edge_cases.cpp -o edge_cases   (x86-64: -mavx2 -mfma)
//   edge_cases <problems per kind> <seed>      writes kind,side,M,branch,r1,r2,tof (mu = 1, prograde)
//   edge_cases cells <timing set>...           how many cells, and how much memory, each set uses
// kind: tlong, tshort (ends of T), lambda (|lambda| near 1), tmin (near the minimum time), seam (from one cell to the next)
// side: in, out (the pair at the boundary); far: further outside; a, b: the pair at a seam. kind plain, side in: random problems inside.
#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <random>
#include <set>
#include <string>

#include "../../src/glam_direct.cpp"

using namespace glam::kernel;
struct P { double r1[3], r2[3], tof; int M, br; };
// the cell that answers p, or -1: outside the tables
static long where(const P& p) {
    double v[6];
    int st = 0;
    const Job j{p.r1, p.r2, &p.tof, 1.0, nullptr, false, p.M, p.br, v, v + 3, &st};
    const std::size_t zero = 0;
    Lean<D1> g;
    lean_geometry(j, &zero, g);
    unsigned good;
    if (!p.M) {
        if (!Tr<D1>::bits(g.ok)) return -1;
        const double* c = find_zero(g.lam.v, g.l2.v, g.s2.v, g.T.v);
        return c ? (long)((c - zero_tab.cell) / kCell) : -1;
    }
    MView m;
    m_view(p.M, 5000, m);
    Half<D1> w;
    half_angle(g, m, w);
    good = w.good;
    if (!good) return -1;
    const int k = m.idx[(p.br > 0 ? 2 * kMB * kMV : 0) + w.key[0] * kMV + h_bin(w.h.v)];
    return k == 0xFFFF ? -1 : k;
}
static void put(const char* kind, const char* side, const P& p) {
    std::printf("%s,%s,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", kind, side, p.M, p.br, p.r1[0], p.r1[1], p.r1[2], p.r2[0], p.r2[1], p.r2[2], p.tof);
}
static int cells(int n, char** files) {
    std::puts("| set | problems | cells used | memory they fill | 90 % of the solves use | answered by the tables |\n|---|---|---|---|---|---|");
    for (int a = 0; a < n; ++a) {
        std::FILE* f = std::fopen(files[a], "rb");
        long long N = 0;
        if (!f || std::fread(&N, 8, 1, f) != 1 || N <= 0) return 2;
        std::fseek(f, 0, SEEK_END);
        const std::size_t w = (std::size_t)(std::ftell(f) - 8) / 8 / (std::size_t)N;
        std::fseek(f, 8, SEEK_SET);
        std::vector<double> d(w);
        std::vector<long> use(8192);
        long in = 0, all = 0;
        while (std::fread(d.data(), 8, w, f) == w)
            for (int br = 1; br >= (w == 9 ? -1 : 1); br -= 2) {
                const P p{{d[0], d[1], d[2]}, {d[3], d[4], d[5]}, d[6], w == 9 ? (int)d[8] : 0, br};
                const long c = where(p);
                ++all;
                if (c >= 0) { ++in; ++use[(std::size_t)c]; }
            }
        std::fclose(f);
        std::sort(use.rbegin(), use.rend());
        long used = 0, most = 0, sum = 0;
        for (long u : use) { used += u > 0; if (sum < 0.9 * (double)in) { sum += u; ++most; } }
        std::printf("| %s | %lld | %ld | %.0f kB | %ld (%.0f kB) | %.2f %% |\n", files[a], N, used, (double)(used * kCell * 8) / 1024, most, (double)(most * kCell * 8) / 1024, 100.0 * (double)in / (double)all);
    }
    return 0;
}
int main(int argc, char** argv) {
    if (argc < 3 || !direct_init()) return 2;
    if (!std::strcmp(argv[1], "cells")) return cells(argc - 2, argv + 2);
    const int n = std::atoi(argv[1]);
    std::mt19937_64 g(std::strtoull(argv[2], nullptr, 10));
    std::uniform_real_distribution<double> U(0, 1);
    std::normal_distribution<double> G;
    const int Ms[] = {1, 2, 3, 5, 20, 300, 100000};
    struct Geo { double u[3], w[3], R1, R2; };
    const auto geo = [&] {
        Geo o;
        double nu = 0, nw = 0, d = 0;
        for (double& x : o.u) { x = G(g); nu += x * x; }
        for (double& x : o.u) x /= std::sqrt(nu);
        for (int k = 0; k < 3; ++k) { o.w[k] = G(g); d += o.w[k] * o.u[k]; }
        for (int k = 0; k < 3; ++k) { o.w[k] -= d * o.u[k]; nw += o.w[k] * o.w[k]; }
        const double s = (o.u[0] * o.w[1] - o.u[1] * o.w[0] < 0 ? -1 : 1) / std::sqrt(nw);  // u x w towards +z
        for (double& x : o.w) x *= s;
        o.R1 = std::pow(10, U(g) * 2 - 1); o.R2 = o.R1 * std::pow(10, U(g) * 1.4 - .7);
        return o;
    };
    const auto at = [](const Geo& o, double th, P& p) {
        for (int k = 0; k < 3; ++k) { p.r1[k] = o.R1 * o.u[k]; p.r2[k] = o.R2 * (std::cos(th) * o.u[k] + std::sin(th) * o.w[k]); }
    };
    const auto unit = [](const P& p) {  // tof of T = 1
        double a = 0, b = 0, c = 0;
        for (int k = 0; k < 3; ++k) { a += p.r1[k] * p.r1[k]; b += p.r2[k] * p.r2[k]; c += (p.r1[k] - p.r2[k]) * (p.r1[k] - p.r2[k]); }
        const double s = (std::sqrt(a) + std::sqrt(b) + std::sqrt(c)) / 2;
        return s * std::sqrt(s / 2);
    };
    // bisect q between a (where() = wa) and b until nothing lies between; set(q) must fill p
    const auto pair = [&](double a, double b, const std::function<void(double)>& set, P& p, const char* kind, bool seam) {
        set(a); const long wa = where(p);
        for (;;) {
            const double m = a + (b - a) / 2;
            if (m == a || m == b) break;
            set(m);
            ((seam ? where(p) == wa : (where(p) < 0) == (wa < 0)) ? a : b) = m;
        }
        set(a); const long x = where(p); put(kind, seam ? "a" : x < 0 ? "out" : "in", p);
        set(b); const long y = where(p); put(kind, seam ? "b" : y < 0 ? "out" : "in", p);
        return b;
    };
    int c[7] = {};  // plain, tlong, tshort, lambda, tmin, seam 0, seam M
    for (long tries = 0; tries < 400L * n; ++tries) {
        const Geo o = geo();
        P p;
        const double th = .05 + U(g) * (2 * M_PI - .1);
        at(o, th, p);
        const double t1 = unit(p);
        p.br = U(g) < .5 ? -1 : 1;
        p.M = U(g) < .5 ? 0 : Ms[(int)(U(g) * 7)];
        if (!p.M) p.br = 1;
        const auto tof = [&](double t) { p.tof = t; };
        const double lo = p.M ? 3.2 * p.M : .1;
        tof(t1 * lo * std::pow(10, U(g) * (p.M ? 1 : 2)));
        const bool in = where(p) >= 0;
        if (in && c[0] < 2 * n) { ++c[0]; put("plain", "in", p); }
        if (!in) continue;
        const double t0 = p.tof;
        if (c[1] < n && !(p.M && U(g) < .5)) {  // long flights
            tof(t0 * 1e30);
            if (where(p) < 0) { ++c[1]; const double e = pair(t0, t0 * 1e30, tof, p, "tlong", false); tof(e * std::pow(10, 4 * U(g))); if (where(p) < 0) put("tlong", "far", p); }
        }
        if (!p.M && c[2] < n) {  // short flights
            tof(t0 * 1e-9);
            if (where(p) < 0) { ++c[2]; const double e = pair(t0, t0 * 1e-9, tof, p, "tshort", false); tof(e * std::pow(10, -4 * U(g))); if (where(p) < 0) put("tshort", "far", p); }
        }
        if (p.M && c[4] < n) {  // the minimum time: downwards in time to where the tables hand over (the search stops above Tm)
            double b = t0, a = t0;
            tof(b);
            for (int k = 0; k < 4000 && where(p) >= 0; ++k) { a = b; b *= .998; tof(b); }
            if (where(p) < 0 && b > t1 * 1.5 * p.M) {
                ++c[4];
                const double e = pair(a, b, tof, p, "tmin", false);
                tof(e * (1 - 9.9e-6 * U(g))); if (where(p) < 0) put("tmin", "far", p);
            }
        }
        if (p.M && c[3] < n) {  // |lambda| near 1: the angle towards 0 or 360 degrees, equal radii, T kept
            Geo q = o; q.R2 = q.R1;
            const double T = t0 / t1, end = U(g) < .5 ? 1e-6 : 2 * M_PI - 1e-6;
            const auto ang = [&](double a) { at(q, a, p); p.tof = T * unit(p); };
            ang(th);
            if (where(p) >= 0) {
                ang(end);
                if (where(p) < 0) {
                    ++c[3];
                    const double e = pair(th, end, ang, p, "lambda", false), z = end < 1 ? 0 : 2 * M_PI;
                    ang(z + (e - z) * std::pow(10, -3 * U(g))); if (where(p) < 0) put("lambda", "far", p);
                }
            }
        }
        if (c[p.M ? 6 : 5] < n) {  // one cell to the next
            const double b = t0 * (1.0 + .8 * U(g));
            tof(t0); const long wa = where(p);
            tof(b); const long wb = where(p);
            if (wb >= 0 && wb != wa) { ++c[p.M ? 6 : 5]; pair(t0, b, tof, p, "seam", true); }
        }
        if (c[0] >= 2 * n && c[1] >= n && c[2] >= n && c[3] >= n && c[4] >= n && c[5] >= n && c[6] >= n) break;
    }
    std::fprintf(stderr, "plain %d, tlong %d, tshort %d, lambda %d, tmin %d, seams %d + %d\n", c[0], c[1], c[2], c[3], c[4], c[5], c[6]);
}
