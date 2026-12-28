// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// g-lam C interface implementation (see include/glam/glam_c.h). A thin layer over lambert.hpp.
#ifndef GLAM_BUILDING_LIBRARY
#define GLAM_BUILDING_LIBRARY
#endif
#include "../include/glam/glam_c.h"

#include <algorithm>
#include <cstddef>
#include <thread>
#include <vector>

#include "../include/glam/lambert.hpp"
#include "glam_isa.hpp"

#if (defined(__x86_64__) || defined(_M_X64)) && defined(_MSC_VER)
#include <intrin.h>
#endif

namespace {

glam::Options opts(int retro, int M, int branch) {
    glam::Options o;
    o.revolutions = M;
    o.branch = branch < 0 ? glam::Branch::short_period : glam::Branch::long_period;
    o.direction = retro ? glam::Direction::retrograde : glam::Direction::prograde;
    return o;
}

// Whether this processor (and operating system) can run glam_isa.cpp.
bool isa_supported() {
    if (!glam::kernel::isa_built()) return false;
#if defined(__x86_64__) || defined(_M_X64)
#if defined(_MSC_VER) && !defined(__clang__)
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
const bool kIsa = isa_supported();

glam::Status solve_one(const double* r1, const double* r2, double tof, double mu, const glam::Options& o, double* v1,
                       double* v2) {
    if (kIsa) return glam::detail::solve_with(glam::kernel::isa_one, r1, r2, tof, mu, o, v1, v2);
    return glam::solve(r1, r2, tof, mu, o, v1, v2);
}

glam::Vec3 v3(const double* a) { return {a[0], a[1], a[2]}; }

template <class F>
int parallel_for(int n, int nthreads, F&& body) {
    if (n <= 0) return 0;
    const unsigned hw = std::thread::hardware_concurrency();
    int nt = nthreads > 0 ? nthreads : (int)(hw ? hw : 1u);
    nt = std::max(1, std::min(nt, n / 256 + 1));
    std::vector<int> solved((size_t)nt, 0);
    auto run = [&](size_t c) {
        const int t = (int)c;
        const int lo = (int)((long long)n * t / nt), hi = (int)((long long)n * (t + 1) / nt);
        for (int i = lo; i < hi; ++i) solved[(size_t)t] += body(i) == GLAM_OK;
    };
    glam::detail::run_chunks((size_t)nt, run);
    int s = 0;
    for (int v : solved) s += v;
    return s;
}

}  // namespace

extern "C" {

const char* glam_version(void) { return GLAM_VERSION_STRING; }

const char* glam_status_string(int status) {
    if (status < 0 || status > 4) return "unknown status";
    return glam::to_string((glam::Status)status);
}

int glam_solve(const double r1[3], const double r2[3], double tof, double mu, int retrograde, int M, int branch,
               double v1[3], double v2[3]) {
    return (int)solve_one(r1, r2, tof, mu, opts(retrograde, M, branch), v1, v2);
}

int glam_solve_plane(const double r1[3], const double r2[3], double tof, double mu, const double normal[3],
                     int retrograde, int M, int branch, double v1[3], double v2[3]) {
    glam::Options o = opts(retrograde, M, branch);
    if (normal) o.plane_normal = v3(normal);
    return (int)solve_one(r1, r2, tof, mu, o, v1, v2);
}

int glam_solve_all(const double r1[3], const double r2[3], double tof, double mu, int retrograde, int Mmax, int cap,
                   double* v1, double* v2, int* Ms, int* branches) {
    if (cap < 1) return -GLAM_INVALID_INPUT;
    // never search beyond what fits in the caller's buffer
    const int Mfit = std::min(Mmax, (cap - 1) / 2);
    if (kIsa && Mmax >= 0) {  // one call per solution: the same bits as glam_solve
        for (int M = 0, n = 0;; ++M) {
            if (M > Mfit) return n;
            for (int b = M ? -1 : 0; b <= (M ? 1 : 0); b += 2) {
                const glam::Status s = solve_one(r1, r2, tof, mu, opts(retrograde, M, b), v1 + 3 * n, v2 + 3 * n);
                if (s == glam::Status::no_solution) return n;
                if (s != glam::Status::ok) return -(int)s;
                Ms[n] = M;
                branches[n++] = b;
            }
        }
    }
    const glam::SolutionSet s = glam::solve_all(v3(r1), v3(r2), tof, mu, Mfit,
                                                retrograde ? glam::Direction::retrograde : glam::Direction::prograde);
    if (s.status != glam::Status::ok) return -(int)s.status;
    const std::size_t n = s.solutions.size();
    for (std::size_t i = 0; i < n; ++i) {
        const glam::Result& r = s.solutions[i];
        for (std::size_t k = 0; k < 3; ++k) { v1[3 * i + k] = r.v1[k]; v2[3 * i + k] = r.v2[k]; }
        Ms[i] = r.revolutions;
        branches[i] = (int)r.branch;
    }
    return (int)n;
}

int glam_max_revolutions(const double r1[3], const double r2[3], double tof, double mu, int retrograde) {
    return glam::max_revolutions(v3(r1), v3(r2), tof, mu, retrograde ? glam::Direction::retrograde : glam::Direction::prograde);
}

double glam_minimum_tof(const double r1[3], const double r2[3], double mu, int retrograde, int M) {
    return glam::minimum_tof(v3(r1), v3(r2), mu, M, retrograde ? glam::Direction::retrograde : glam::Direction::prograde);
}

int glam_solve_sens(const double r1[3], const double r2[3], double tof, double mu, int retrograde, int M, int branch,
                    int order, double v1[3], double v2[3], double* dz, double* d2z) {
    if (!dz || (order == 2 && !d2z)) return GLAM_INVALID_INPUT;
    return (int)glam::sensitivities(r1, r2, tof, mu, opts(retrograde, M, branch), order, v1, v2, dz, d2z);
}

double glam_error_estimate(const double r1[3], const double r2[3], double tof, const double v1[3], const double v2[3],
                           const double* dz) {
    return glam::error_estimate(r1, r2, tof, v1, v2, dz);
}

int glam_solve_batch(int n, const double* r1, const double* r2, const double* tof, double mu, int retrograde, int M,
                     int branch, double* v1, double* v2, int* status, int nthreads) {
    if (n <= 0) return 0;
    return (int)glam::detail::solve_batch_with(kIsa ? glam::kernel::isa_batch : glam::detail::kNativeBatch, (std::size_t)n, r1, r2,
                                               tof, mu, opts(retrograde, M, branch), v1, v2, status, nthreads);
}

int glam_solve_sens_batch(int n, const double* r1, const double* r2, const double* tof, double mu, int retrograde,
                          int M, int branch, int order, double* v1, double* v2, double* dz, double* d2z, int* status,
                          int nthreads) {
    const glam::Options o = opts(retrograde, M, branch);
    if (order == 2 && !d2z) {
        for (int i = 0; i < n; ++i) status[i] = GLAM_INVALID_INPUT;
        return 0;
    }
    return parallel_for(n, nthreads, [&](int i) {
        return status[i] = (int)glam::sensitivities(r1 + 3 * i, r2 + 3 * i, tof[i], mu, o, order, v1 + 3 * i, v2 + 3 * i,
                                                    dz + 42 * i, order == 2 ? d2z + 294 * i : nullptr);
    });
}

}  // extern "C"
