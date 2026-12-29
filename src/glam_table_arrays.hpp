// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The table files as arrays (cmake/embed_table.cmake), for compilers without .incbin. Each starts with the padding that
// GLAM_EMBED of glam_direct.cpp gives it.
#pragma once
#include <cstdint>
extern "C" {
extern const std::uint64_t glam_table_zero[], glam_table_m1[], glam_table_m2[], glam_table_m3[], glam_table_half[];
}
