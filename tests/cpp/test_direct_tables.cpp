// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The tables of glam_direct.cpp must be built in and accepted: if they were not, the library would still give right answers,
// only more slowly, and no other test would notice.
#include <cstdio>
#if defined(_MSC_VER)
#include <intrin.h>
#endif

#include <glam/lambert.hpp>

int main() {
#if defined(_M_X64) && defined(_MSC_VER)
    int r[4], q[4];
    __cpuidex(r, 1, 0); __cpuidex(q, 7, 0);
    if (!(r[2] >> 12 & 1) || !(q[1] >> 5 & 1)) { std::puts("no AVX2 + FMA here"); return 0; }
#elif defined(__x86_64__)
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma")) { std::puts("no AVX2 + FMA here"); return 0; }
#endif
    const bool ok = glam::uses_tables();
    std::puts(ok ? "tables loaded" : "TABLES REFUSED");
    return !ok;
}
