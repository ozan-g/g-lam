// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// g-lam public C++ API.
//
//     #include <glam/lambert.hpp>
//
//     glam::Vec3 r1{1, 0, 0}, r2{0, 1, 0};
//     glam::Result s = glam::solve(r1, r2, /*tof=*/1.0, /*mu=*/1.0);
//     if (s) use(s.v1, s.v2); else std::puts(glam::to_string(s.status));
//
// Lambert's problem: given two position vectors r1, r2, a time of flight tof > 0 and the
// gravitational parameter mu > 0, find the velocities v1 (at r1) and v2 (at r2) of the
// two-body (Keplerian) arc that connects them. Any consistent units may be used.
//
// Conventions (identical in the C, Python and MATLAB interfaces):
//   direction    prograde: the motion is counter-clockwise about +z (the angular momentum has a
//                positive z component); retrograde: the opposite. This selects the transfer
//                angle in (0, pi) or (pi, 2 pi).
//   plane_normal optional reference axis, replacing +z in the definition of prograde (useful
//                for polar or arbitrary-plane transfers, where h_z ~ 0). When r1 and r2 are
//                antipodal (to within rounding), r1 x r2 does not define a plane; with a
//                plane_normal the transfer plane is the one through r1 and r2 whose normal is
//                closest to it (its component perpendicular to r1). Zero = not given.
//   revolutions  M, the number of complete revolutions (0, 1, 2, ...).
//   branch       for M >= 1 there are two solutions (or none): short_period has the smaller
//                semi-major axis, long_period the larger. Ignored for M = 0.
//
// Errors are reported through Status; no function throws except through std::bad_alloc from
// solve_all's std::vector. All functions are reentrant and thread-safe: they keep no mutable
// state (the guess tables are compile-time constants).
//
// This header is the stable interface. The lower-level functions in glam.hpp and sens.hpp
// (solve0, solveM, solve_all with raw arrays, solve_sens) are what the benchmarks call; they skip
// input validation and may change between minor versions.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <system_error>
#include <thread>
#include <vector>

#include "glam.hpp"
#include "sens.hpp"
#include "version.hpp"

namespace glam {

#ifdef GLAM_USE_TABLES
// The table solver of src/glam_tables.cpp (CMake target glam::tables), chosen for the processor when the program starts. Every
// file of a program must agree on GLAM_USE_TABLES. one is null on processors without AVX2 and FMA, and until the program's
// static objects are initialised: the solver of these headers then does the work.
namespace kernel {
struct TableSolver {
    void (*one)(const Job&, std::size_t, std::size_t);
    void (*batch)(const Job&, std::size_t, std::size_t);
    int (*pair)(const Job&, double*);  // both solutions for M >= 1; null without the tables
    bool tables;
};
extern const TableSolver table_solver;
}  // namespace kernel
#endif

using Vec3 = std::array<double, 3>;

enum class Status : int {
    ok = 0,                   // solved
    no_solution = 1,          // M >= 1 and tof is below the minimum time of flight for M revolutions
    invalid_input = 2,        // non-finite value, tof <= 0, mu <= 0, M < 0, a zero position vector, or
                              // magnitudes so extreme that the problem or its answer cannot be
                              // represented in double precision (see docs/usage.md, "Units")
    degenerate_geometry = 3,  // r1 and r2 collinear (transfer angle 0, or pi without a plane_normal, or a
                              // plane_normal parallel to r1): the transfer plane is undefined
    not_converged = 4,        // the iteration failed or produced a non-finite result. Never observed in
                              // validation of solve (docs/validation.md); solve_sens also returns it for times of
                              // flight outside about 1e-76 .. 1e24 of the time scale (docs/limitations.md)
};

inline const char* to_string(Status s) noexcept {
    switch (s) {
        case Status::ok: return "ok";
        case Status::no_solution: return "no solution: the time of flight is below the minimum for this number of revolutions";
        case Status::invalid_input: return "invalid input: non-finite value, tof <= 0, mu <= 0, revolutions < 0 or zero position vector";
        case Status::degenerate_geometry: return "degenerate geometry: r1 and r2 are collinear, so the transfer plane is undefined";
        case Status::not_converged: return "not converged: the iteration failed (please report this case)";
    }
    return "unknown status";
}

enum class Direction : int { prograde = 0, retrograde = 1 };
enum class Branch : int { short_period = -1, none = 0, long_period = 1 };

struct Options {
    int revolutions = 0;                  // M
    Branch branch = Branch::long_period;  // used only when revolutions >= 1
    Direction direction = Direction::prograde;
    Vec3 plane_normal{0.0, 0.0, 0.0};     // optional reference axis (see above); zero = +z, no antipodal plane
};

struct Result {
    Status status = Status::invalid_input;
    Vec3 v1{}, v2{};          // written only when status == ok
    int revolutions = 0;
    Branch branch = Branch::none;
    bool ok() const noexcept { return status == Status::ok; }
    explicit operator bool() const noexcept { return ok(); }
};

struct Sensitivities {
    Status status = Status::invalid_input;
    Vec3 v1{}, v2{};
    int order = 0;
    // z = (v1, v2) (6 entries), y = (r1, r2, tof) (7 entries).
    // jacobian[j][i] = dz_j / dy_i
    std::array<std::array<double, 7>, 6> jacobian{};
    // hessian[(j * 7 + i) * 7 + k] = d2 z_j / dy_i dy_k (filled when order == 2)
    std::array<double, 6 * 7 * 7> hessian{};
    double d2(int j, int i, int k) const noexcept { return hessian[(std::size_t)((j * 7 + i) * 7 + k)]; }
    bool ok() const noexcept { return status == Status::ok; }
    explicit operator bool() const noexcept { return ok(); }
};

struct SolutionSet {
    Status status = Status::invalid_input;  // ok, invalid_input, degenerate_geometry or not_converged
    std::vector<Result> solutions;          // M = 0, (1, short), (1, long), (2, short), ...
};

namespace api_detail {

// Inputs are scaled by exact powers of two, which introduces no rounding:
//   length  r -> 2^p r     (when |r| is far outside the range in which |r|^4 in |r1 x r2|^2 is representable)
//   time    t -> 2^q t     (when mu, after the length scaling, is far from 1)
// with mu -> 2^(3p - 2q) mu, so that the solution is unchanged up to v -> 2^(p - q) v.
// Typical units (km, m, AU; s, day) need neither, and are passed through bit for bit.
struct Scaled {
    double r1[3], r2[3], mu, tof;
    double n[3];
    bool has_n = false;
    int p = 0, q = 0;
    const double* nref() const { return has_n ? n : nullptr; }
};

inline bool finite3(const double* a) { return std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]); }
inline double maxabs3(const double* a) { return std::fmax(std::fabs(a[0]), std::fmax(std::fabs(a[1]), std::fabs(a[2]))); }

// Common validation. Returns ok and fills sc, or the error status.
inline Status prepare(const double* r1, const double* r2, double tof, double mu, int M, Scaled& sc,
                      const double* normal = nullptr) noexcept {
    if (!finite3(r1) || !finite3(r2) || !std::isfinite(tof) || !std::isfinite(mu) || !(tof > 0) || !(mu > 0) || M < 0)
        return Status::invalid_input;
    sc.has_n = false;
    if (normal && (normal[0] != 0 || normal[1] != 0 || normal[2] != 0)) {  // NaN != 0: validated below
        if (!finite3(normal)) return Status::invalid_input;
        const double nm = maxabs3(normal);
        if (nm > 0) {  // normalise the magnitude (exactly) so that products with r cannot overflow
            const int e = std::ilogb(nm);
            for (int i = 0; i < 3; ++i) sc.n[i] = std::ldexp(normal[i], -e);
            sc.has_n = true;
        }
    }
    const double m1 = maxabs3(r1), m2 = maxabs3(r2);
    if (!(m1 > 0) || !(m2 > 0)) return Status::invalid_input;
    const double m = std::fmax(m1, m2);
    constexpr double lo = 0x1p-100, hi = 0x1p+100;
    if (m >= lo && m <= hi && std::fmin(m1, m2) >= 0x1p-200) {
        for (int i = 0; i < 3; ++i) { sc.r1[i] = r1[i]; sc.r2[i] = r2[i]; }
        sc.p = 0;
    } else {
        sc.p = -std::ilogb(m);
        for (int i = 0; i < 3; ++i) { sc.r1[i] = std::ldexp(r1[i], sc.p); sc.r2[i] = std::ldexp(r2[i], sc.p); }
        if (!(std::ldexp(std::fmin(m1, m2), sc.p) >= 0x1p-200)) return Status::invalid_input;
    }
    // mu after length scaling is mu 2^(3p); bring it near 1 with a time scaling when it is far off
    // (also covers subnormal mu, which would otherwise lose significant bits in sqrt(mu)).
    // Binary exponent of mu read from its bits (no libm call; subnormal mu reads as -1023 and
    // takes the scaled path, where ilogb gives its true exponent).
    std::uint64_t mb;
    std::memcpy(&mb, &mu, sizeof mb);
    const int emu0 = (int)((mb >> 52) & 0x7ff) - 1023;
    const int emu = (emu0 == -1023 ? std::ilogb(mu) : emu0) + 3 * sc.p;
    if (emu0 != -1023 && emu >= -100 && emu <= 100) {
        sc.q = 0;
        sc.mu = std::ldexp(mu, 3 * sc.p);
        sc.tof = tof;
    } else {
        sc.q = emu >= 0 ? emu / 2 : -((1 - emu) / 2);  // floor(emu / 2)
        sc.mu = std::ldexp(mu, 3 * sc.p - 2 * sc.q);
        sc.tof = std::ldexp(tof, sc.q);
    }
    if (!std::isnormal(sc.mu) || !std::isnormal(sc.tof) || !std::isfinite(sc.tof)) return Status::invalid_input;
    return Status::ok;
}

// Status of a failed iteration. A flight time below 1e-100 of the gravitational time scale sqrt(s^3 / mu)
// can overflow x^3 (x ~ 1 / T): such magnitudes are an input error, anything else is a defect.
inline Status failed(const Scaled& sc) {
    const double s = maxabs3(sc.r1) + maxabs3(sc.r2);
    return sc.tof * std::sqrt(sc.mu / s) / s < 1e-100 ? Status::invalid_input : Status::not_converged;
}

inline bool finite_out(const double* v1, const double* v2) { return finite3(v1) && finite3(v2); }

// Undo the scaling on a velocity: v = 2^(q - p) v'. False when the result is not representable
// (overflow, or underflow of the whole vector below the smallest normal double).
inline bool unscale(const Scaled& sc, double* v) {
    const int e = sc.q - sc.p;
    if (!e) return true;
    const double m = maxabs3(v);
    for (int i = 0; i < 3; ++i) v[i] = std::ldexp(v[i], e);
    const double ms = maxabs3(v);
    return std::isfinite(ms) && (m == 0 || ms >= 0x1p-1022);
}

}  // namespace api_detail

// ----------------------------------------------------------------------------- single solution
namespace api_detail {

// The safeguarded solver behind every call: scaling, reference normals, degenerate geometry, and any
// problem the kernel does not accept.
GLAM_NOINLINE inline Status solve_general(const double r1[3], const double r2[3], double tof, double mu, const Options& opt,
                                          double v1[3], double v2[3]) noexcept {
    Scaled sc;
    const Status st = prepare(r1, r2, tof, mu, opt.revolutions, sc, opt.plane_normal.data());
    if (st != Status::ok) return st;
    const bool cw = opt.direction == Direction::retrograde;
    const double* nref = sc.nref();
    double a1[3], a2[3];
    if (opt.revolutions == 0) {
        const int it = solve0(sc.r1, sc.r2, sc.tof, sc.mu, cw, a1, a2, 1e-4, 60, nref);
        if (it == 0) return Status::degenerate_geometry;
        if (it < 0) return failed(sc);
    } else {
        double b1[3], b2[3];
        const int k = solveM(sc.r1, sc.r2, sc.tof, sc.mu, cw, opt.revolutions, a1, a2, b1, b2, nullptr, 1e-4, 60, nref);
        if (k == -1) return Status::degenerate_geometry;
        if (k == -2) return failed(sc);
        if (k == 0) return Status::no_solution;
        if (opt.branch != Branch::short_period)
            for (int i = 0; i < 3; ++i) { a1[i] = b1[i]; a2[i] = b2[i]; }
    }
    if (!finite_out(a1, a2)) return failed(sc);
    if (!unscale(sc, a1) || !unscale(sc, a2)) return Status::invalid_input;
    for (int i = 0; i < 3; ++i) { v1[i] = a1[i]; v2[i] = a2[i]; }
    return Status::ok;
}

}  // namespace api_detail

namespace detail {

// Batch and single calls go through a kernel function (kernel.hpp) that solves problems [lo, hi) of a
// Job and marks those it leaves to the safeguarded solver. The C library passes the version chosen for
// the processor at run time; C++ callers get the one for the instruction set they compile for.
using KernelFn = void (*)(const kernel::Job&, std::size_t, std::size_t);

// What the kernel needs to know once per call. Per-problem inputs it checks itself.
inline bool kernel_options_ok(double mu, const Options& o) noexcept {
    const double* n = o.plane_normal.data();
    const double m = std::fabs(n[0]) + std::fabs(n[1]) + std::fabs(n[2]);
    return mu >= 0x1p-200 && mu <= 0x1p+200 && o.revolutions >= 0 && (m == 0 || (m >= 0x1p-100 && m <= 0x1p+100));
}
inline kernel::Job make_job(const double* r1, const double* r2, const double* tof, double mu, const Options& o,
                            double* v1, double* v2, int* status) noexcept {
    const double* n = o.plane_normal.data();
    const bool ref = n[0] != 0 || n[1] != 0 || n[2] != 0;
    return {r1, r2, tof, mu, ref ? n : nullptr, o.direction == Direction::retrograde, o.revolutions,
            o.branch == Branch::short_period ? -1 : 1, v1, v2, status};
}

template <class Fn>
inline Status solve_with(Fn&& one, const double r1[3], const double r2[3], double tof, double mu, const Options& opt,
                         double v1[3], double v2[3]) noexcept {
    if (kernel_options_ok(mu, opt)) {
        int st = -1;
        one(make_job(r1, r2, &tof, mu, opt, v1, v2, &st), std::size_t{0}, std::size_t{1});
        if (st >= 0) return (Status)st;
    }
    return api_detail::solve_general(r1, r2, tof, mu, opt, v1, v2);
}

// Problems [lo, hi) of a batch; returns the number solved. S: Status or int.
template <class S>
inline std::size_t solve_chunk(KernelFn fn, std::size_t lo, std::size_t hi, const double* r1, const double* r2,
                               const double* tof, double mu, const Options& opt, double* v1, double* v2, S* status) noexcept {
    constexpr std::size_t kBlock = 256;
    int st[kBlock];
    const bool use = fn && kernel_options_ok(mu, opt);
    std::size_t solved = 0;
    for (std::size_t i = lo; i < hi; i += kBlock) {
        const std::size_t n = (std::min)(kBlock, hi - i);
        if (use) fn(make_job(r1 + 3 * i, r2 + 3 * i, tof + i, mu, opt, v1 + 3 * i, v2 + 3 * i, st), 0, n);
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t q = i + k;
            const int s = use && st[k] >= 0 ? st[k]
                                            : (int)api_detail::solve_general(r1 + 3 * q, r2 + 3 * q, tof[q], mu, opt, v1 + 3 * q, v2 + 3 * q);
            status[q] = (S)s;
            solved += s == 0;
        }
    }
    return solved;
}

#ifdef GLAM_KERNEL
inline void native_one(const kernel::Job& j, std::size_t lo, std::size_t hi) { kernel::solve_range_as<kernel::D1>(j, lo, hi); }
inline void native_batch(const kernel::Job& j, std::size_t lo, std::size_t hi) { kernel::solve_range_as<kernel::Wide>(j, lo, hi); }
constexpr KernelFn kNativeBatch = native_batch;
#else
constexpr KernelFn kNativeBatch = nullptr;
#endif

}  // namespace detail

// Pointer form (no allocation): v1, v2 receive 3 doubles each when the status is ok.
inline Status solve(const double r1[3], const double r2[3], double tof, double mu, const Options& opt,
                    double v1[3], double v2[3]) noexcept {
#ifdef GLAM_USE_TABLES
    if (kernel::table_solver.one) return detail::solve_with(kernel::table_solver.one, r1, r2, tof, mu, opt, v1, v2);
#endif
#ifdef GLAM_KERNEL
    return detail::solve_with(detail::native_one, r1, r2, tof, mu, opt, v1, v2);
#else
    return api_detail::solve_general(r1, r2, tof, mu, opt, v1, v2);
#endif
}

inline Result solve(const Vec3& r1, const Vec3& r2, double tof, double mu, const Options& opt = {}) noexcept {
    Result r;
    r.status = solve(r1.data(), r2.data(), tof, mu, opt, r.v1.data(), r.v2.data());
    r.revolutions = opt.revolutions;
    r.branch = opt.revolutions == 0 ? Branch::none : (opt.branch == Branch::short_period ? Branch::short_period : Branch::long_period);
    return r;
}

// ----------------------------------------------------------------------------- feasibility
// Largest M for which solutions exist (0 if only the zero-revolution solution exists), or -1 on
// invalid or degenerate input. Uses T_min(M) > M pi (docs/tmin_bound.md): the answer is
// floor(T/pi) or floor(T/pi) - 1, so a single existence test decides it.
inline int max_revolutions(const Vec3& r1, const Vec3& r2, double tof, double mu,
                           Direction dir = Direction::prograde, const Vec3& plane_normal = {}) noexcept {
    api_detail::Scaled sc;
    if (api_detail::prepare(r1.data(), r2.data(), tof, mu, 0, sc, plane_normal.data()) != Status::ok) return -1;
    Geom g;
    if (!make_geom(sc.r1, sc.r2, sc.tof, sc.mu, dir == Direction::retrograde, g, sc.nref())) return -1;
    const double f = std::floor(g.T / kPi);
    if (!(f >= 1)) return 0;
    const int Mc = f > 2e9 ? 2000000000 : (int)f;
    double xl, xr;
    const int k = solveM_x(g, Mc, xl, xr);
    return k == 2 ? Mc : Mc - 1;
}

// Minimum time of flight for M >= 1 complete revolutions (the bottom of the T(x) curve), in the
// caller's time unit; NaN on invalid or degenerate input or M < 1.
inline double minimum_tof(const Vec3& r1, const Vec3& r2, double mu, int M,
                          Direction dir = Direction::prograde, const Vec3& plane_normal = {}) noexcept {
    api_detail::Scaled sc;
    if (M < 1 || api_detail::prepare(r1.data(), r2.data(), 1.0, mu, M, sc, plane_normal.data()) != Status::ok) return NAN;
    Geom g;
    if (!make_geom(sc.r1, sc.r2, sc.tof, sc.mu, dir == Direction::retrograde, g, sc.nref())) return NAN;
    LamCtx k{g.lambda, g.l2, g.l3, g.sig2};
    k.Mpi = M * kPi;
    // Halley on dT/dx = 0 from the x_M table, bracketed in (-1, 1), run to full convergence.
    double xm = xm_guess(g.lambda, (std::max)(g.sigma, 0.03), M), blo = -1.0, bhi = 1.0;
    for (int it = 0; it < 100; ++it) {
        const TD d = tof_derivs(g, k, xm);
        if (d.DT < 0) blo = (std::max)(blo, xm); else bhi = (std::min)(bhi, xm);
        double xn = xm - 2.0 * d.DT * d.DDT / (2.0 * d.DDT * d.DDT - d.DT * d.DDDT);
        if (!(xn > blo && xn < bhi)) xn = 0.5 * (blo + bhi);
        const bool done = std::fabs(xn - xm) <= 4.4e-16 * (1.0 + std::fabs(xm));
        xm = xn;
        if (done) break;
    }
    double Tmin, xl, xr;
    solve_near_min(g, k, M, xm, xl, xr, &Tmin);  // T(x_M) in double-double, rounded once
    // T = tof sqrt(2 mu / s) / s in scaled units; the time scaling t -> 2^q t is undone exactly
    return std::ldexp(Tmin * g.s / std::sqrt(2.0 * sc.mu / g.s), -sc.q);
}

// ----------------------------------------------------------------------------- all solutions
// Every solution with 0..max_revolutions complete revolutions (fewer if the time of flight does
// not allow that many), ordered M = 0, (1, short), (1, long), (2, short), ...
inline SolutionSet solve_all(const Vec3& r1, const Vec3& r2, double tof, double mu, int max_revs,
                             Direction dir = Direction::prograde, const Vec3& plane_normal = {}) {
    SolutionSet out;
    api_detail::Scaled sc;
    out.status = api_detail::prepare(r1.data(), r2.data(), tof, mu, max_revs < 0 ? -1 : 0, sc, plane_normal.data());
    if (out.status != Status::ok) return out;
#ifdef GLAM_USE_TABLES
    if (kernel::table_solver.one) {  // the bits of solve()
        Options q;
        q.direction = dir;
        q.plane_normal = plane_normal;
        for (int M = 0;; ++M) {
            Result w[2];
            q.revolutions = M;
            int st = -1;
            if (M && kernel::table_solver.pair && detail::kernel_options_ok(mu, q)) {
                double v[12];
                st = kernel::table_solver.pair(detail::make_job(r1.data(), r2.data(), &tof, mu, q, nullptr, nullptr, nullptr), v);
                if (st == 0)
                    for (std::size_t b = 0; b < 2; ++b) {
                        w[b].status = Status::ok;
                        w[b].revolutions = M;
                        w[b].branch = b ? Branch::long_period : Branch::short_period;
                        for (std::size_t k = 0; k < 3; ++k) { w[b].v1[k] = v[6 * b + k]; w[b].v2[k] = v[6 * b + 3 + k]; }
                    }
            }
            const std::size_t nb = M ? 2 : 1;
            for (std::size_t b = 0; st < 0 && b < nb; ++b) {
                q.branch = M && !b ? Branch::short_period : Branch::long_period;
                w[b] = solve(r1, r2, tof, mu, q);
                if (!w[b]) st = (int)w[b].status;
            }
            if (st == (int)Status::no_solution) return out;
            if (st > 0) { out.status = (Status)st; out.solutions.clear(); return out; }
            out.solutions.insert(out.solutions.end(), w, w + nb);
            if (M == max_revs) return out;
        }
    }
#endif
    Geom g;
    if (!make_geom(sc.r1, sc.r2, sc.tof, sc.mu, dir == Direction::retrograde, g, sc.nref())) { out.status = Status::degenerate_geometry; return out; }
    // T_min(M) > M pi: no M above floor(T/pi) can have a solution. Capped so that 2 M + 1 fits an int.
#ifdef GLAM_ABL_TMIN
    const double f = max_revs;
#else
    const double f = std::floor(g.T / kPi);
#endif
    const int Mcap = (int)(std::min<double>)(max_revs, (std::min)(f, 1073741823.0));
    std::vector<Solution> buf(2 * (std::size_t)Mcap + 1);
    Options o;
    o.plane_normal = plane_normal;
    // solve() gives problems whose lengths need scaling to the safeguarded solver: the same here, for equal bits
    const int n = glam::solve_all(sc.r1, sc.r2, sc.tof, sc.mu, dir == Direction::retrograde, Mcap, buf.data(), (int)buf.size(),
                                  sc.nref(), sc.p == 0 && detail::kernel_options_ok(mu, o));
    if (n < 0) { out.status = n == -2 ? api_detail::failed(sc) : Status::degenerate_geometry; return out; }
    out.solutions.resize((size_t)n);
    for (std::size_t i = 0; i < (std::size_t)n; ++i) {
        Result& r = out.solutions[i];
        Solution& b = buf[i];
        if (!api_detail::finite_out(b.v1, b.v2)) { out.status = api_detail::failed(sc); out.solutions.clear(); return out; }
        if (!api_detail::unscale(sc, b.v1) || !api_detail::unscale(sc, b.v2)) {
            out.status = Status::invalid_input; out.solutions.clear(); return out;
        }
        for (std::size_t k = 0; k < 3; ++k) { r.v1[k] = b.v1[k]; r.v2[k] = b.v2[k]; }
        r.status = Status::ok;
        r.revolutions = b.M;
        r.branch = b.branch < 0 ? Branch::short_period : b.branch > 0 ? Branch::long_period : Branch::none;
    }
    return out;
}

// ----------------------------------------------------------------------------- sensitivities
// Exact first (order = 1) or first and second (order = 2) partial derivatives of z = (v1, v2)
// with respect to y = (r1, r2, tof). Pointer form: dz receives 42 doubles (dz[j*7+i]), d2z 294
// (d2z[(j*7+i)*7+k]) when order == 2 (may be null for order 1).
inline Status sensitivities(const double r1[3], const double r2[3], double tof, double mu, const Options& opt, int order,
                            double v1[3], double v2[3], double* dz, double* d2z) noexcept {
    if (order != 1 && order != 2) return Status::invalid_input;
    api_detail::Scaled sc;
    const Status st = api_detail::prepare(r1, r2, tof, mu, opt.revolutions, sc, opt.plane_normal.data());
    if (st != Status::ok) return st;
    double J[6][7], a1[3], a2[3];
    double H[294];
    const int br = opt.branch == Branch::short_period ? -1 : 1;
    const int k = solve_sens(sc.r1, sc.r2, sc.tof, sc.mu, opt.direction == Direction::retrograde, opt.revolutions, br, a1, a2, J,
                             order == 2 ? H : nullptr, sc.nref());
    if (k == -1) return Status::degenerate_geometry;
    if (k == -2) return api_detail::failed(sc);
    if (k == 0) return Status::no_solution;
    if (!api_detail::finite_out(a1, a2)) return api_detail::failed(sc);
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 7; ++i)
            if (!std::isfinite(J[j][i])) return api_detail::failed(sc);
    if (order == 2)
        for (double h : H)
            if (!std::isfinite(h)) return api_detail::failed(sc);
    // Undo the power-of-two scaling. With r' = 2^p r, t' = 2^q t, v' = 2^(p-q) v, each derivative
    // picks up 2^(q-p) for v and 2^p (position) or 2^q (time) per differentiation variable:
    //   dv/dy_i = 2^(q - p + e_i) dv'/dy'_i,  d2v/dy_i dy_k = 2^(q - p + e_i + e_k) d2v'/dy'_i dy'_k,
    // with e_i = p for the six position components and q for tof.
    const int p = sc.p, q = sc.q;
    // A derivative too large for double precision in the caller's units makes the result invalid_input
    // (underflow to zero is accepted: its absolute error is below the smallest double). Outputs are
    // written only when every value is representable.
    auto ex = [&](int i) { return i < 6 ? p : q; };
    if (p || q) {
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < 7; ++i) {
                const int e = q - p + ex(i);
                if (e && !std::isfinite(J[j][i] = std::ldexp(J[j][i], e))) return Status::invalid_input;
            }
        if (order == 2)
            for (int j = 0; j < 6; ++j)
                for (int i = 0; i < 7; ++i)
                    for (int k2 = 0; k2 < 7; ++k2) {
                        const int e = q - p + ex(i) + ex(k2);
                        double& h = H[(j * 7 + i) * 7 + k2];
                        if (e && !std::isfinite(h = std::ldexp(h, e))) return Status::invalid_input;
                    }
    }
    double u1[3] = {a1[0], a1[1], a1[2]}, u2[3] = {a2[0], a2[1], a2[2]};
    if (!api_detail::unscale(sc, u1) || !api_detail::unscale(sc, u2)) return Status::invalid_input;
    for (int i = 0; i < 3; ++i) { v1[i] = u1[i]; v2[i] = u2[i]; }
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 7; ++i) dz[j * 7 + i] = J[j][i];
    if (order == 2)
        for (int i = 0; i < 294; ++i) d2z[i] = H[i];
    return Status::ok;
}

inline Sensitivities sensitivities(const Vec3& r1, const Vec3& r2, double tof, double mu, const Options& opt = {},
                                   int order = 1) noexcept {
    Sensitivities s;
    s.order = order;
    s.status = sensitivities(r1.data(), r2.data(), tof, mu, opt, order, s.v1.data(), s.v2.data(), &s.jacobian[0][0],
                             order == 2 ? s.hessian.data() : nullptr);
    return s;
}

// ----------------------------------------------------------------------------- error estimate
// How far solve()'s velocities may be from the exact solution for the given doubles, as a relative
// error: the larger of |dv1| / |v1| and |dv2| / |v2|, where dz are the first derivatives from
// sensitivities() for the same problem:
//     8 eps (1 + max over v1, v2 of  sqrt(sum_ij (dv_j/dy_i |y_i|)^2) / |v|),   eps = 2^-52.
// The sum is the condition number: rounding inside the solver acts like a relative change of a few eps
// in the inputs. An estimate, not a proven bound: the factor 8 was chosen on solutions with known
// errors (docs/validation.md). It is meant as an upper limit, so the actual error is typically about
// twenty times smaller. It says nothing about errors already present in r1, r2, tof or mu.
// NaN when the derivatives or the velocities are not finite, or a velocity is zero.
inline double error_estimate(const double r1[3], const double r2[3], double tof, const double v1[3], const double v2[3],
                             const double* dz) noexcept {
    const double y[7] = {r1[0], r1[1], r1[2], r2[0], r2[1], r2[2], tof};
    double worst = 0.0;
    for (int h = 0; h < 2; ++h) {
        const double* v = h ? v2 : v1;
        const double n = std::hypot(v[0], v[1], v[2]);
        double sum = 0.0;
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 7; ++i) {
                const double e = dz[(3 * h + j) * 7 + i] * y[i] / n;
                sum += e * e;
            }
        if (!std::isfinite(sum)) return std::numeric_limits<double>::quiet_NaN();
        worst = std::fmax(worst, sum);
    }
    return 8.0 * 2.220446049250313e-16 * (1.0 + std::sqrt(worst));
}

// The same for one problem, computing the derivatives itself. NaN when there is no solution or no derivative.
inline double error_estimate(const Vec3& r1, const Vec3& r2, double tof, double mu, const Options& opt = {}) noexcept {
    double v1[3], v2[3], dz[42];
    if (sensitivities(r1.data(), r2.data(), tof, mu, opt, 1, v1, v2, dz, nullptr) != Status::ok)
        return std::numeric_limits<double>::quiet_NaN();
    return error_estimate(r1.data(), r2.data(), tof, v1, v2, dz);
}

// ----------------------------------------------------------------------------- mu derivatives
// Derivatives with respect to the gravitational parameter, from an order-2 Sensitivities result
// (order 1 suffices for dz_dmu). Exact: the solution scales as z(r, t; mu) = sqrt(mu) w(r, t sqrt(mu)),
// which gives
//   dz/dmu        = (z + t z_t) / (2 mu)
//   d2z/dmu2      = (-z + t z_t + t^2 z_tt) / (4 mu^2)
//   d2z/dy_i dmu  = (z_{y_i} + t z_{y_i t}) / (2 mu)  (+ z_t / (2 mu) for y_i = t)
struct MuSensitivities {
    std::array<double, 6> dz_dmu{}, d2z_dmu2{};
    std::array<std::array<double, 7>, 6> d2z_dy_dmu{};
};

inline MuSensitivities mu_sensitivities(const Sensitivities& s, double tof, double mu) noexcept {
    MuSensitivities m;
    const double z[6] = {s.v1[0], s.v1[1], s.v1[2], s.v2[0], s.v2[1], s.v2[2]};
    for (int j = 0; j < 6; ++j) {
        const double zt = s.jacobian[(std::size_t)j][6];
        m.dz_dmu[(std::size_t)j] = (z[j] + tof * zt) / (2 * mu);
        if (s.order == 2) {
            m.d2z_dmu2[(std::size_t)j] = (-z[j] + tof * zt + tof * tof * s.d2(j, 6, 6)) / (4 * mu * mu);
            for (int i = 0; i < 7; ++i)
                m.d2z_dy_dmu[(std::size_t)j][(std::size_t)i] =
                    (s.jacobian[(std::size_t)j][(std::size_t)i] + tof * s.d2(j, i, 6) + (i == 6 ? zt : 0.0)) / (2 * mu);
        }
    }
    return m;
}

// ----------------------------------------------------------------------------- batches
namespace detail {
// Runs run(0) ... run(nt - 1), each on its own thread. If the system refuses to start a thread, the
// chunks that have none run on the calling thread, so the batch still completes. run must not throw.
template <class F>
void run_chunks(std::size_t nt, F& chunk) {
    if (nt <= 1) { chunk(std::size_t{0}); return; }
#if defined(__MINGW32__) && (defined(__x86_64__) || defined(__i386__))
    // MinGW sets the x87 unit of the main thread to 64-bit precision, while Windows starts other threads with 53. MinGW's
    // mathematical functions use that unit, so their last bit could depend on the thread: give each thread the caller's setting.
    unsigned short x87 = 0;
    __asm__ __volatile__("fnstcw %0" : "=m"(x87));
    auto run = [&chunk, x87](std::size_t t) { __asm__ __volatile__("fldcw %0" : : "m"(x87)); chunk(t); };
#else
    F& run = chunk;
#endif
    std::vector<std::thread> th;
    th.reserve(nt);
    std::size_t t = 0;
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
    try {
        for (; t < nt; ++t) th.emplace_back(std::ref(run), t);
    } catch (const std::system_error&) {
    }
#else
    for (; t < nt; ++t) th.emplace_back(std::ref(run), t);
#endif
    for (; t < nt; ++t) run(t);
    for (auto& x : th) x.join();
}

template <class S>
inline std::size_t solve_batch_with(KernelFn fn, std::size_t n, const double* r1, const double* r2, const double* tof, double mu,
                                    const Options& opt, double* v1, double* v2, S* status, int nthreads) {
    unsigned hw = std::thread::hardware_concurrency();
    std::size_t nt = nthreads > 0 ? (std::size_t)nthreads : (hw ? hw : 1u);
    nt = std::max<std::size_t>(1, std::min<std::size_t>(nt, n / 1024 + 1));  // a thread start costs about 1000 solves
    std::vector<std::size_t> solved(nt, 0);
    auto run = [&](std::size_t t) {
        solved[t] = solve_chunk(fn, n * t / nt, n * (t + 1) / nt, r1, r2, tof, mu, opt, v1, v2, status);
    };
    run_chunks(nt, run);
    std::size_t s = 0;
    for (auto v : solved) s += v;
    return s;
}
}  // namespace detail

// Solves n independent problems (arrays row-major: r1[n][3], r2[n][3], tof[n]; v1, v2 [n][3];
// status[n]) on nthreads threads (<= 0: all hardware threads). Returns the number solved. Each thread
// solves several problems at a time in vector registers; the results do not depend on n, on the order
// of the problems or on the number of threads.
inline std::size_t solve_batch(std::size_t n, const double* r1, const double* r2, const double* tof, double mu,
                               const Options& opt, double* v1, double* v2, Status* status, int nthreads = 0) {
#ifdef GLAM_USE_TABLES
    if (kernel::table_solver.batch)
        return detail::solve_batch_with(kernel::table_solver.batch, n, r1, r2, tof, mu, opt, v1, v2, status, nthreads);
#endif
    return detail::solve_batch_with(detail::kNativeBatch, n, r1, r2, tof, mu, opt, v1, v2, status, nthreads);
}

inline const char* version() noexcept { return GLAM_VERSION_STRING; }

// Whether solve, solve_batch and solve_all read their answers from the tables (link glam::tables; see docs/install.md).
inline bool uses_tables() noexcept {
#ifdef GLAM_USE_TABLES
    return kernel::table_solver.tables;
#else
    return false;
#endif
}

}  // namespace glam
