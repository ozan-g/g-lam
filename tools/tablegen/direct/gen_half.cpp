// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// half.bin: h / sqrt(d) as a function of q = Tm / T, h = sqrt(d / ((1 + c)(1 + c + c^2))), d = 1 - q, c = q^(1/3).
// 16 cells per octave of q in (2^-60, 1] and one for q = 1; ten doubles each: the centre and the Taylor coefficients 0..8 there.
// usage: gen_half half.bin
#include <cmath>
#include <cstdio>
int main(int argc, char** argv) {
    if (argc != 2 || sizeof(long double) < 10 || 1.0L + 0x1p-62L == 1.0L) { std::puts("needs an output file and 80-bit long double"); return 1; }
    constexpr int kOct = 60, kCells = 16 * kOct;
    std::FILE* f = std::fopen(argv[1], "wb");
    if (!f) return 1;
    for (int i = 0; i <= kCells; ++i) {
        const long double m = i == kCells ? 1.0L : ldexpl(1 + (i % 16 + 0.5L) / 16, i / 16 - kOct);
        long double c[12], a[12], b[12], p[12], s[12];  // series of c; a = 1 + c; b = 1 + c + c^2; p = a b; s = p^(-1/2)
        c[0] = cbrtl(m);
        for (int k = 0; k < 11; ++k) c[k + 1] = c[k] * ((1.0L / 3 - k) / (k + 1)) / m;
        for (int k = 0; k < 12; ++k) {
            long double u = 0;
            for (int j = 0; j <= k; ++j) u += c[j] * c[k - j];
            a[k] = c[k] + (k == 0); b[k] = a[k] + u;
        }
        for (int k = 0; k < 12; ++k) { p[k] = 0; for (int j = 0; j <= k; ++j) p[k] += a[j] * b[k - j]; }
        s[0] = 1 / sqrtl(p[0]);
        for (int k = 1; k < 12; ++k) {
            long double u = 0;
            for (int j = 1; j <= k; ++j) u += (-0.5L * j - (k - j)) * p[j] * s[k - j];
            s[k] = u / (k * p[0]);
        }
        double o[10] = {(double)m};
        for (int k = 0; k < 9; ++k) o[k + 1] = (double)s[k];
        std::fwrite(o, 8, 10, f);
    }
    std::fclose(f);
}
