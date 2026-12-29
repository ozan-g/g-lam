// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The tables of glam_direct.cpp must be built in and accepted: if they were not, the library would still give right answers,
// only more slowly, and no other test would notice.
#include <cstdio>

#include "../../src/glam_direct.hpp"

int main() {
#if defined(__x86_64__)
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma")) { std::puts("no AVX2 + FMA here"); return 0; }
#endif
    const bool ok = glam::kernel::direct_init();
    std::puts(ok ? "tables loaded" : "TABLES REFUSED");
    return !ok;
}
