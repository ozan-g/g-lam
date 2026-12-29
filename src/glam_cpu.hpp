// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Whether this processor (and operating system) can run glam_isa.cpp and glam_direct.cpp. For files compiled without AVX2.
#pragma once
#include "glam_isa.hpp"

#if (defined(__x86_64__) || defined(_M_X64)) && defined(_MSC_VER)
#include <intrin.h>
#endif

namespace {
// Clang for Windows (clang-cl) takes Microsoft's way: the variables behind __builtin_cpu_supports are in a runtime library
// that it does not link.
#if defined(_MSC_VER) && defined(__clang__) && defined(__x86_64__)
__attribute__((target("xsave")))
#endif
bool isa_supported() {
    if (!glam::kernel::isa_built()) return false;
#if defined(__x86_64__) || defined(_M_X64)
#if defined(_MSC_VER)
    int r[4];
    __cpuid(r, 0);
    if (r[0] < 7) return false;
    __cpuidex(r, 1, 0);
    const bool fma = r[2] >> 12 & 1, osxsave = r[2] >> 27 & 1;
    if (!fma || !osxsave || (_xgetbv(0) & 6) != 6) return false;
    __cpuidex(r, 7, 0);
    return r[1] >> 5 & 1;
#else
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#endif
#else
    return true;
#endif
}
}  // namespace
