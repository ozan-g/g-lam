// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Entry points of glam_isa.cpp.
#pragma once
#include <cstddef>

namespace glam {
namespace kernel {
struct Job;
void isa_batch(const Job& j, std::size_t lo, std::size_t hi);  // vector lanes
void isa_one(const Job& j, std::size_t lo, std::size_t hi);    // one lane, same bits
bool isa_built();                                              // false: compiled without hardware FMA
}  // namespace kernel
}  // namespace glam
