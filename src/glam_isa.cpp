// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The solver kernel (include/glam/kernel.hpp) for the C library. On x86-64 this file alone is compiled
// with AVX2 and FMA enabled and is entered only after a run-time check of the processor (glam_c.cpp),
// so the library still runs on any x86-64. It must therefore not define any inline function that
// another translation unit might share: it includes only the kernel, whose functions are all static.
#define GLAM_KERNEL_NS isa
#include "../include/glam/kernel.hpp"

#include "glam_isa.hpp"

namespace glam {
namespace kernel {
#ifdef GLAM_KERNEL
void isa_batch(const Job& j, std::size_t lo, std::size_t hi) { solve_range_as<Wide>(j, lo, hi); }
void isa_one(const Job& j, std::size_t lo, std::size_t hi) { solve_range_as<D1>(j, lo, hi); }
bool isa_built() { return true; }
#else
void isa_batch(const Job&, std::size_t, std::size_t) {}
void isa_one(const Job&, std::size_t, std::size_t) {}
bool isa_built() { return false; }
#endif
}  // namespace kernel
}  // namespace glam
