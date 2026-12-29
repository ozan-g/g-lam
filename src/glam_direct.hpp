// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Entry points of glam_direct.cpp, the table-only solver of the C library. A status of -1 leaves the problem to the caller.
#pragma once
#include <cstddef>
#include <cstdint>

namespace glam {
namespace kernel {
struct Job;
bool direct_init();  // call once before anything else, on a processor that can run glam_isa.cpp; false: not built in
void direct_batch(const Job& j, std::size_t lo, std::size_t hi);  // vector lanes
void direct_one(const Job& j, std::size_t lo, std::size_t hi);    // one lane, same bits
// Both solutions of problem 0 of j (rev >= 1): out = v1, v2 short-period, v1, v2 long-period. 0 solved, 1 no solution, -1
int direct_pair(const Job& j, double* out);
// Problems list[0..n) (null: 0..n) that share rev, branch and direction. mus: one mu per problem, or null for j.mu.
// w1, w2 not null: both solutions, the long-period one there and the short-period one in j.v1, j.v2; branch is ignored.
void direct_rows(const Job& j, const double* mus, const std::uint32_t* list, std::size_t n, double* w1, double* w2);
}  // namespace kernel
}  // namespace glam
