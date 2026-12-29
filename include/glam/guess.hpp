// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Starting guess of the zero-revolution solver, scalar form.
// The functions are static because this header is also compiled with AVX2 enabled (src/glam_isa.cpp): merged
// across translation units, an AVX2 copy could end up in the code for processors without it.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>

#include "guess_table.hpp"

namespace glam {

// Does the guess table cover T?
#ifdef GLAM_ABL_GUESS
static inline bool in_table(double) { return false; }
#else
static inline bool in_table(double T) { return T >= 0x1p-12 && T < 0x1p+41; }
#endif
static_assert(glam_table::E0 == -12 && glam_table::E1 == 40, "in_table and the table agree");

// Starting guess x for a T in the table (tools/tablegen/gen_table.py; scalar form of kernel.hpp's zero_guess).
static inline double guess(double lambda, double sigma, double sig2, double T) {
    std::int64_t w;
    std::memcpy(&w, &T, sizeof w);
    const int q = sig2 < 1.0 ? (int)(sig2 * 32.0) : 31;
    const unsigned m = glam_table::cell_index[(lambda < 0 ? 32 : 0) + q][(w >> 52) - 1023 - glam_table::E0];
    const float* c = glam_table::cell[(m >> 2) + (((unsigned)(w >> 49) & 7u) >> (3 - (m & 3)))];
    const double s = (lambda / (1.0 + sigma) - c[0]) * c[1], t = (T - c[2]) * c[3];
    double x = 0;
    for (int i = 5; i >= 0; --i) {
        const float* a = c + 4 + 6 * i;
        x = x * s + ((((((double)a[5] * t + a[4]) * t + a[3]) * t + a[2]) * t + a[1]) * t + a[0]);
    }
    return x - 1.0;
}

// Starting guess for any T, used outside the table. Long flights: T = pi (2 w)^(-3/2) (1 + O(w)), w = 1 + x,
// since the terms of relative order w^(1/2) cancel. Otherwise Izzo's starters, with T(0) = acos(lambda) +
// lambda sigma and T(1) = 2/3 (1 - lambda^3) free of cancellation.
static inline double guess_outside(double l, double sigma, double sig2, double T) {
#ifndef GLAM_ABL_GUESS
    if (T >= 0x1p+41) {
        const double c = std::cbrt(3.14159265358979323846 / T);
        return 0.5 * c * c - 1.0;
    }
#endif
    const double T1 = 2.0 / 3 * (l > 0 ? sig2 * (1 + l + l * l) / (1 + l) : 1 - l * l * l);
    const double T0 = (l > 0 ? 2.0 * std::asin(std::sqrt(0.5 * sig2 / (1.0 + l))) : std::acos(l)) + l * sigma;
    if (T >= T0) return -(T - T0) / (T - T0 + 4.0);
    if (T <= T1) return T1 * (T1 - T) / (0.4 * (1.0 - l * l * l * l * l) * T) + 1.0;
    return std::exp(std::log(T / T0) * 0.69314718055994529 / std::log(T1 / T0)) - 1.0;
}

}  // namespace glam
