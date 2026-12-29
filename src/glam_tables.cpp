// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The table solver for users of the C++ headers and for the MATLAB interface: lambert.hpp calls it when GLAM_USE_TABLES is
// defined. With CMake, link glam::tables. Without it, see docs/install.md. This file itself is compiled without AVX2.
#include "../include/glam/lambert.hpp"
#include "glam_cpu.hpp"
#include "glam_direct.hpp"

namespace glam {
namespace kernel {
namespace {
TableSolver choose() {
    if (!isa_supported()) return {};
    if (direct_init()) return {direct_one, direct_batch, direct_pair, true};
    return {isa_one, isa_batch, nullptr, false};
}
}  // namespace
extern const TableSolver table_solver;
const TableSolver table_solver = choose();
}  // namespace kernel
}  // namespace glam
