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
#include "glam_direct.hpp"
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
const bool kDirect = kIsa && glam::kernel::direct_init();  // the tables of glam_direct.cpp are built in and usable
const glam::detail::KernelFn kOne = kDirect ? glam::kernel::direct_one : glam::kernel::isa_one;
const glam::detail::KernelFn kBatch = kDirect ? glam::kernel::direct_batch : kIsa ? glam::kernel::isa_batch : glam::detail::kNativeBatch;

glam::Status solve_one(const double* r1, const double* r2, double tof, double mu, const glam::Options& o, double* v1,
                       double* v2) {
    if (kIsa) return glam::detail::solve_with(kOne, r1, r2, tof, mu, o, v1, v2);
    return glam::solve(r1, r2, tof, mu, o, v1, v2);
}

// Both solutions for M >= 1, out = v1, v2 short-period, v1, v2 long-period. The bits are those of solve_one.
glam::Status solve_both(const double* r1, const double* r2, double tof, double mu, glam::Options o, double* out) {
    if (o.revolutions < 1) return glam::Status::invalid_input;
    if (kDirect && glam::detail::kernel_options_ok(mu, o)) {
        const int s = glam::kernel::direct_pair(glam::detail::make_job(r1, r2, &tof, mu, o, nullptr, nullptr, nullptr), out);
        if (s >= 0) return (glam::Status)s;
    }
    double w[12];
    for (int b = 0; b < 2; ++b) {
        o.branch = b ? glam::Branch::long_period : glam::Branch::short_period;
        const glam::Status s = solve_one(r1, r2, tof, mu, o, w + 6 * b, w + 6 * b + 3);
        if (s != glam::Status::ok) return s;
    }
    std::copy(w, w + 12, out);
    return glam::Status::ok;
}

glam::Vec3 v3(const double* a) { return {a[0], a[1], a[2]}; }

// Splits n problems into contiguous parts, one per thread; body(lo, hi) returns the number solved.
template <class F>
int parallel_ranges(int n, int nthreads, F&& body) {
    if (n <= 0) return 0;
    const unsigned hw = std::thread::hardware_concurrency();
    int nt = nthreads > 0 ? nthreads : (int)(hw ? hw : 1u);
    nt = std::max(1, std::min(nt, n / 2048 + 1));
    std::vector<int> solved((size_t)nt, 0);
    auto run = [&](size_t c) {
        solved[c] = body((size_t)((long long)n * (long long)c / nt), (size_t)((long long)n * (long long)(c + 1) / nt));
    };
    glam::detail::run_chunks((size_t)nt, run);
    int s = 0;
    for (int v : solved) s += v;
    return s;
}

// Problems [lo, hi), each with its own settings. Blocks of rows are grouped by (M, branch, direction), so that equal
// settings share the vector code; the grouping cannot change a bit of any answer.
struct Rows { const double *r1, *r2, *tof, *mu; const int *retro, *M, *branch; double *v1, *v2; int* status; };
int solve_rows(const Rows& R, std::size_t lo, std::size_t hi) {
    constexpr std::size_t kBlock = 2048;
    std::uint64_t key[kBlock];
    std::uint32_t list[kBlock];
    int st[kBlock], solved = 0;
    for (std::size_t at = lo; at < hi; at += kBlock) {
        const std::size_t n = std::min(kBlock, hi - at);
        bool same = true;
        for (std::size_t k = 0; k < n; ++k) {
            const int M = R.M ? R.M[at + k] : 0;
            const bool shortp = M > 0 && R.branch && R.branch[at + k] < 0, cw = R.retro && R.retro[at + k] != 0;
            key[k] = M < 0 ? ~std::uint64_t{0} : (std::uint64_t)M << 2 | (std::uint64_t)!shortp << 1 | (std::uint64_t)cw;
            same &= key[k] == key[0];
            list[k] = (std::uint32_t)k;
            st[k] = -1;
        }
        const auto options = [&](std::uint64_t q) { return opts((int)(q & 1), (int)(q >> 2), q & 2 ? 1 : -1); };
        if (kDirect) {
            if (!same) std::sort(list, list + n, [&](std::uint32_t a, std::uint32_t b) { return key[a] != key[b] ? key[a] < key[b] : a < b; });
            for (std::size_t a = 0, b; a < n; a = b) {
                const std::uint64_t q = key[list[a]];
                for (b = a + 1; b < n && key[list[b]] == q;) ++b;
                if (q == ~std::uint64_t{0}) continue;
                const std::size_t p = 3 * at;
                const glam::kernel::Job j = glam::detail::make_job(R.r1 + p, R.r2 + p, R.tof + at, 1.0, options(q), R.v1 + p, R.v2 + p, st);
                glam::kernel::direct_rows(j, R.mu + at, same ? nullptr : list + a, b - a, nullptr, nullptr);
            }
        }
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t i = at + k, p = 3 * i;
            if (key[k] == ~std::uint64_t{0}) st[k] = GLAM_INVALID_INPUT;
            else if (st[k] < 0) st[k] = (int)solve_one(R.r1 + p, R.r2 + p, R.tof[i], R.mu[i], options(key[k]), R.v1 + p, R.v2 + p);
            R.status[i] = st[k];
            solved += st[k] == GLAM_OK;
        }
    }
    return solved;
}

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

int glam_solve_both(const double r1[3], const double r2[3], double tof, double mu, int retrograde, int M, double v1_short[3],
                    double v2_short[3], double v1_long[3], double v2_long[3]) {
    double w[12];
    const glam::Status s = solve_both(r1, r2, tof, mu, opts(retrograde, M, 1), w);
    if (s == glam::Status::ok)
        for (int k = 0; k < 3; ++k) { v1_short[k] = w[k]; v2_short[k] = w[3 + k]; v1_long[k] = w[6 + k]; v2_long[k] = w[9 + k]; }
    return (int)s;
}

int glam_solve_all(const double r1[3], const double r2[3], double tof, double mu, int retrograde, int Mmax, int cap,
                   double* v1, double* v2, int* Ms, int* branches) {
    if (cap < 1) return -GLAM_INVALID_INPUT;
    // never search beyond what fits in the caller's buffer
    const int Mfit = std::min(Mmax, (cap - 1) / 2);
    if (kIsa && Mmax >= 0) {  // one call per solution: the same bits as glam_solve
        for (int M = 0, n = 0;; ++M) {
            if (M > Mfit) return n;
            if (M && kDirect) {
                double w[12];
                const glam::Status s = solve_both(r1, r2, tof, mu, opts(retrograde, M, 1), w);
                if (s == glam::Status::no_solution) return n;
                if (s != glam::Status::ok) return -(int)s;
                for (int b = 0; b < 2; ++b, ++n) {
                    std::copy(w + 6 * b, w + 6 * b + 3, v1 + 3 * n);
                    std::copy(w + 6 * b + 3, w + 6 * b + 6, v2 + 3 * n);
                    Ms[n] = M; branches[n] = b ? 1 : -1;
                }
                continue;
            }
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
    return (int)glam::detail::solve_batch_with(kBatch, (std::size_t)n, r1, r2, tof, mu, opts(retrograde, M, branch), v1, v2, status, nthreads);
}

int glam_solve_rows(int n, const double* r1, const double* r2, const double* tof, const double* mu, const int* retrograde,
                    const int* M, const int* branch, double* v1, double* v2, int* status, int nthreads) {
    const Rows R = {r1, r2, tof, mu, retrograde, M, branch, v1, v2, status};
    return parallel_ranges(n, nthreads, [&](std::size_t lo, std::size_t hi) { return solve_rows(R, lo, hi); });
}

int glam_solve_both_batch(int n, const double* r1, const double* r2, const double* tof, double mu, int retrograde, int M,
                          double* v1_short, double* v2_short, double* v1_long, double* v2_long, int* status, int nthreads) {
    const glam::Options o = opts(retrograde, M, 1);
    const bool direct = kDirect && M >= 1 && glam::detail::kernel_options_ok(mu, o);
    return parallel_ranges(n, nthreads, [&](std::size_t lo, std::size_t hi) {
        constexpr std::size_t kBlock = 256;
        int st[kBlock], solved = 0;
        for (std::size_t at = lo; at < hi; at += kBlock) {
            const std::size_t c = std::min(kBlock, hi - at), p = 3 * at;
            if (direct)
                glam::kernel::direct_rows(glam::detail::make_job(r1 + p, r2 + p, tof + at, mu, o, v1_short + p, v2_short + p, st), nullptr,
                                          nullptr, c, v1_long + p, v2_long + p);
            for (std::size_t k = 0; k < c; ++k) {
                const std::size_t i = at + k, q = 3 * i;
                status[i] = direct && st[k] >= 0 ? st[k]
                    : glam_solve_both(r1 + q, r2 + q, tof[i], mu, retrograde, M, v1_short + q, v2_short + q, v1_long + q, v2_long + q);
                solved += status[i] == GLAM_OK;
            }
        }
        return solved;
    });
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
