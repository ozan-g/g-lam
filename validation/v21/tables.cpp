// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Truncation and rounding error of the tables of src/glam_direct.cpp, measured in 80-bit arithmetic (x86-64 only):
// Tm for M >= 1, and x read at random (lambda, h) for M >= 1 and (lambda, T) for M = 0. Largest and 99th percentile per row.
//   c++ -std=c++17 -O2 -mavx2 -mfma -ffp-contract=off -DGLAM_TABLE_DIR='"src/direct"' -I. -Isrc -Iinclude validation/v21/tables.cpp
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "../../src/glam_direct.cpp"
#undef S
#include "../../tools/tablegen/direct/multi_ld.hpp"

using namespace glam::kernel;
static void row(const char* what, int M, std::vector<double>& e, int outside) {
    std::sort(e.begin(), e.end());
    std::printf("%-22s M %8d  p99 %.1e  max %.1e  (%zu inside the tables, %d left to the 2.0 solver)\n", what, M,
                e.empty() ? 0 : e[e.size() * 99 / 100], e.empty() ? 0 : e.back(), e.size(), outside);
}
int main() {
    static_assert(sizeof(long double) > 10 && __LDBL_MANT_DIG__ == 64, "needs 80-bit long double");
    if (!direct_init()) return 2;
    std::mt19937_64 g(1);
    std::uniform_real_distribution<double> U(0, 1);
    bool bad = false;
    const auto draw = [&] { const double q = U(g), l = q < .5 ? U(g) : 1 - std::pow(10., -4 * U(g)); return U(g) < .5 ? -l : l; };
    {
        std::vector<double> e;
        int out = 0;
        for (int i = 0; i < 400000; ++i) {
            const double l = draw(), T = std::pow(10., -3 + 8 * U(g));
            const R s2 = (1 - (R)l) * (1 + (R)l);
            const double* c = find_zero(l, l * l, (double)s2, T);
            if (!c) { ++out; continue; }
            // forward error of x, from the time that belongs to it
            const R x = (R)zero_num(c, l, (double)s2, T) / T;
            const TD t = tofx(x, l, s2);
            e.push_back((double)(fabsl((t.T - T) / t.d1) / std::max<R>(1, fabsl(x))));
        }
        row("x", 0, e, out);
        bad |= e.back() > 1e-15;
    }
    for (int M : {1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 13, 17, 23, 40, 100, 300, 1000, 10000, 1000000}) {
        MView v;
        m_view(M, 5000, v);
        std::vector<double> et, ex;
        int ot = 0, ox = 0;
        for (int i = 0; i < 20000; ++i) {
            const double l = draw(), h = U(g);
            const R s2 = (1 - (R)l) * (1 + (R)l);
            const MinL m = minm(l, s2, M);
            const int k = lam_key(l, l * l, (double)s2);
            const double* c = v.tm + kTm * k;
            D1 a{(l - c[0]) * c[1]};
            const double T = poly10<D1>(&c, a).v;
            if (T == T) et.push_back((double)fabsl(T / m.T - 1)); else ++ot;
            const int b = U(g) < .5, q = v.idx[(b ? 2 * kMB * kMV : 0) + k * kMV + h_bin(h)];
            if (q == 0xFFFF || T != T) { ++ox; continue; }
            ex.push_back((double)fabsl(cell_eval(v.cell + (std::size_t)q * kCell, l, h) - invh(l, s2, M, m, b ? h : -h)));
        }
        row("minimum time (rel.)", M, et, ot);
        row("x", M, ex, ox);
        bad |= et.back() > 6e-16 || ex.back() > 1e-15;
    }
    std::puts(bad ? "TABLES OUT OF TOLERANCE" : "all tables within tolerance");
    return bad;
}
