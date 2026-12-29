// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The direct solver of the C library: x is read from a table to full accuracy, so the time equation is never evaluated.
//
//   zero revolutions   T x (minus sigma^2 for lambda > 0) is a polynomial in lambda and T on each cell. Cells are unions of
//                      bins of the exponent bits of T and of the difference of the bit patterns of sigma^2 and lambda^2,
//                      which resolves lambda -> 0 and |lambda| -> 1 without a division.
//   M >= 1             x as a polynomial in lambda and h = tan(phi / 2), cos(phi) = (Tm / T)^(1/3), which stays smooth from
//                      the minimum time Tm to T -> infinity. Tm(lambda) comes from a table too.
//   velocities         are linear in x and y = sqrt(sigma^2 + lambda^2 x^2); their coefficients are ready before x is.
//
// M = 1 and 2 have their own tables. One more table holds every M >= 3 as Chebyshev series in 1 / M; it is reduced to the
// table of one M when that M has been used often enough. Until then the same operations reduce only the cells that are needed,
// so an answer never depends on what was solved before.
//
// Problems outside the tables (|lambda| near 1, within 1e-5 of the minimum time, extreme times) go to the solver of kernel.hpp.
// Idea of reading the solution from a table: Russell's ivLam. Tables, coordinates and code are g-lam's own; the programs that
// make the tables are in tools/tablegen/direct/.
//
// On x86-64 this file is compiled for AVX2 + FMA and entered only after a run-time check, like glam_isa.cpp. It must therefore
// not define any function that another translation unit might share: everything here is static, and it uses no std templates.
#define GLAM_KERNEL_NS direct
#include "../include/glam/kernel.hpp"

#include <cstdlib>

#include "glam_direct.hpp"

// The table files are part of the library. GLAM_TABLE_DIR, their folder as a string: the assembler includes them (GCC, Clang).
// GLAM_TABLE_ARRAYS: they are linked in as arrays written by cmake/embed_table.cmake (Microsoft's compiler has no .incbin).
#if defined(GLAM_KERNEL) && (defined(GLAM_TABLE_ARRAYS) || (defined(GLAM_TABLE_DIR) && (defined(__GNUC__) || defined(__clang__))))
#define GLAM_DIRECT 1
#endif

#ifdef GLAM_DIRECT

// ------------------------------------------------------------------ the table files, embedded in the library
// skip: bytes that put the cells of the table, which follow a header and an index, on a 64-byte boundary
#ifdef GLAM_TABLE_ARRAYS
#include "glam_table_arrays.hpp"
#define GLAM_FILE(name, skip) (reinterpret_cast<const unsigned char*>(name) + (skip))
#else
#if defined(__APPLE__)
#define GLAM_RODATA ".section __TEXT,__const\n"
#define GLAM_HIDDEN(n) ".private_extern _" #n "\n"
#define GLAM_SYM(n) "_" #n
#define GLAM_BACK ".text\n"
#elif defined(_WIN32)
#define GLAM_RODATA ".section .rdata,\"dr\"\n"
#define GLAM_HIDDEN(n) ""
#define GLAM_SYM(n) #n
#define GLAM_BACK ".text\n"
#else
#define GLAM_RODATA ".pushsection .rodata\n"
#define GLAM_HIDDEN(n) ".hidden " #n "\n"
#define GLAM_SYM(n) #n
#define GLAM_BACK ".popsection\n"
#endif
#ifdef _WIN32
#define GLAM_LOCAL
#else
#define GLAM_LOCAL __attribute__((visibility("hidden")))
#endif
#define GLAM_EMBED(name, skip, file)                                                                                    \
    __asm__(GLAM_RODATA ".balign 64\n.space " #skip "\n.globl " GLAM_SYM(name) "\n" GLAM_HIDDEN(name)                     \
            GLAM_SYM(name) ":\n.incbin \"" GLAM_TABLE_DIR "/" file "\"\n.balign 64\n" GLAM_BACK);                       \
    extern "C" GLAM_LOCAL const unsigned char name[]
GLAM_EMBED(glam_table_zero, 16, "zero.bin");
GLAM_EMBED(glam_table_m1, 32, "m1.bin");
GLAM_EMBED(glam_table_m2, 32, "m2.bin");
GLAM_EMBED(glam_table_m3, 32, "m3up.bin");
GLAM_EMBED(glam_table_half, 0, "half.bin");
#define GLAM_FILE(name, skip) (name)
#endif

// What the compilers spell differently
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#define GLAM_LIKELY(x) (!!(x))
#define GLAM_NOINLINE __declspec(noinline)
#else
#define GLAM_LIKELY(x) __builtin_expect(!!(x), 1)
#define GLAM_NOINLINE __attribute__((noinline))
#endif

namespace glam {
namespace kernel {
inline namespace GLAM_KERNEL_NS {

// ------------------------------------------------------------------ table layout
// A cell: 8 doubles (centre and scale of lambda, centre and scale of the second variable, 4 more used for M = 0), then the
// coefficients: C0, C1 and C2 powers of lambda for the powers 0..3, 4..7 and 8..11 of the second variable.
constexpr int C0 = 12, C1 = 8, C2 = 4, kCell = 8 + 4 * (C0 + C1 + C2);
constexpr int kE0 = -16, kNT = 37 * 8, kR0 = -14, kNR = 256;      // M = 0: T from 2^-16 to 2^21, 8 bins per octave
constexpr int kMR0 = -8, kMB = 64, kMV = 32, kTm = 12;             // M >= 1: bins of lambda per sign, bins of h, doubles per Tm entry
constexpr int kM0 = 3, kKMax = 24;                                 // the shared table starts at M = 3
constexpr int kHalfOct = 60, kHalfCells = 16 * kHalfOct;

struct ZeroTab { const std::uint16_t* idx; const double* cell; };
struct MTab { const std::uint16_t* idx; const double *tm, *cell; };
struct SharedTab { int n, K; const std::uint16_t* idx; const double *tm, *head, *dat; const std::uint8_t* len; std::uint32_t* at; };
static ZeroTab zero_tab;
static MTab m_tab[2];
static SharedTab mu_tab;
static const double (*half_tab)[10];

// Shared between threads. No std::atomic: its inline functions, compiled here for AVX2, could end up in other files.
#if defined(_MSC_VER) && !defined(__clang__)
GLAM_AI int load_int(int* p) { return *static_cast<volatile int*>(p); }
GLAM_AI std::uint32_t load_count(std::uint32_t* p) { return *static_cast<volatile std::uint32_t*>(p); }
GLAM_AI int claim(int* p, int v) { return (int)_InterlockedCompareExchange(reinterpret_cast<volatile long*>(p), v, 0); }  // the value found
GLAM_AI std::uint32_t add_count(std::uint32_t* p, std::uint32_t v) { return (std::uint32_t)_InterlockedExchangeAdd(reinterpret_cast<volatile long*>(p), (long)v); }
template <class T> GLAM_AI T* load_ptr(T** p) {
    T* v = *const_cast<T* volatile*>(p);
#if defined(_M_ARM64)
    __dmb(_ARM64_BARRIER_ISH);
#else
    _ReadWriteBarrier();
#endif
    return v;
}
template <class T> GLAM_AI void store_ptr(T** p, T* v) { _InterlockedExchangePointer((void* volatile*)p, (void*)v); }
#else
GLAM_AI int load_int(int* p) { return __atomic_load_n(p, __ATOMIC_RELAXED); }
GLAM_AI std::uint32_t load_count(std::uint32_t* p) { return __atomic_load_n(p, __ATOMIC_RELAXED); }
GLAM_AI int claim(int* p, int v) {  // v in place of 0; the value found
    int m = 0;
    __atomic_compare_exchange_n(p, &m, v, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED);
    return m;
}
GLAM_AI std::uint32_t add_count(std::uint32_t* p, std::uint32_t v) { return __atomic_fetch_add(p, v, __ATOMIC_RELAXED); }
template <class T> GLAM_AI T* load_ptr(T** p) { return __atomic_load_n(p, __ATOMIC_ACQUIRE); }
template <class T> GLAM_AI void store_ptr(T** p, T* v) { __atomic_store_n(p, v, __ATOMIC_RELEASE); }
#endif

GLAM_AI const int* ints(const unsigned char* p) { return static_cast<const int*>(static_cast<const void*>(p)); }
GLAM_AI const double* dbls(const unsigned char* p) { return static_cast<const double*>(static_cast<const void*>(p)); }
GLAM_AI const std::uint16_t* shorts(const unsigned char* p) { return static_cast<const std::uint16_t*>(static_cast<const void*>(p)); }

// ------------------------------------------------------------------ polynomials of a cell
#if defined(GLAM_SIMD_NEON)
using Q4 = Pack<D2, 2>;
#else
using Q4 = D4;
#endif
template <int n> GLAM_AI Q4 rowpoly(const double* p, const Q4& a, const Q4& a2, const Q4& a4, const Q4& a8) {
    const auto L = [&](int i) GLAM_LAMBDA_AI { return Tr<Q4>::load(p + 4 * i); };
    const auto q4 = [&](int i) GLAM_LAMBDA_AI { return fma_(fma_(L(i + 3), a, L(i + 2)), a2, fma_(L(i + 1), a, L(i))); };
    if constexpr (n == 12) return fma_(q4(8), a8, fma_(q4(4), a4, q4(0)));
    else if constexpr (n == 8) return fma_(q4(4), a4, q4(0));
    else return q4(0);
}
// the polynomial in lambda, one lane per power 0..3 of the second variable t; returns t
GLAM_AI Q4 cell_rows(const double* c, double lam, double u, double& t, double& t2) {
    const double a = (lam - c[0]) * c[1];
    t = (u - c[2]) * c[3];
    t2 = t * t;
    const double t4 = t2 * t2, aa = a * a, a4 = aa * aa;
    const Q4 A = Tr<Q4>::set(a), A2 = Tr<Q4>::set(aa), A4 = Tr<Q4>::set(a4), A8 = Tr<Q4>::set(a4 * a4), T4 = Tr<Q4>::set(t4);
    return fma_(fma_(rowpoly<C2>(c + 8 + 4 * (C0 + C1), A, A2, A4, A8), T4, rowpoly<C1>(c + 8 + 4 * C0, A, A2, A4, A8)), T4,
                rowpoly<C0>(c + 8, A, A2, A4, A8));
}
GLAM_AI double cell_eval(const double* c, double lam, double u) {
    double t, t2;
    const Q4 r = cell_rows(c, lam, u, t, t2);
#if defined(GLAM_SIMD_NEON)
    const float64x2_t e = vfmaq_n_f64(r.a[0].v, r.a[1].v, t2);
    return fma1(vgetq_lane_f64(e, 1), t, vgetq_lane_f64(e, 0));
#else
    const __m128d e = _mm_fmadd_pd(_mm256_extractf128_pd(r.v, 1), _mm_set1_pd(t2), _mm256_castpd256_pd128(r.v));
    return fma1(_mm_cvtsd_f64(_mm_unpackhi_pd(e, e)), t, _mm_cvtsd_f64(e));
#endif
}
template <class A, class B> struct Same { static constexpr bool value = false; };
template <class A> struct Same<A, A> { static constexpr bool value = true; };
// one cell per lane, same bits as cell_eval
template <class V> GLAM_AI V cell_evals(const double* const* cp, const double* lam, const double* u) {
    constexpr int N = Tr<V>::N;
#if defined(GLAM_SIMD_NEON)
    if constexpr (Same<V, Pack<D2, N / 2>>::value) {
        V o;
        for (int k = 0; k < N / 2; ++k) {
            double t0, t1, q0, q1;
            const Q4 a = cell_rows(cp[2 * k], lam[2 * k], u[2 * k], t0, q0), b = cell_rows(cp[2 * k + 1], lam[2 * k + 1], u[2 * k + 1], t1, q1);
            const float64x2_t x = vfmaq_n_f64(a.a[0].v, a.a[1].v, q0), y = vfmaq_n_f64(b.a[0].v, b.a[1].v, q1);
            o.a[k].v = vfmaq_f64(vzip1q_f64(x, y), vzip2q_f64(x, y), vsetq_lane_f64(t1, vdupq_n_f64(t0), 1));
        }
        return o;
    } else
#endif
    {
        double o[N];
        for (int i = 0; i < N; ++i) o[i] = cell_eval(cp[i], lam[i], u[i]);
        return Tr<V>::load(o);
    }
}

GLAM_AI std::int64_t bits_of(double a) { std::int64_t w; std::memcpy(&w, &a, 8); return w; }

// ------------------------------------------------------------------ geometry and velocities
// v1 = X1 x + Y1 y, v2 = X2 x + Y2 y
template <class V> struct Lean { V X1[3], Y1[3], X2[3], Y2[3], lam, l2, s2, T, iT; typename Tr<V>::M ok; };

template <class V> GLAM_STEP void lean_geometry(const Job& j, const std::size_t* idx, Lean<V>& g, const double* mus = nullptr) {
    constexpr int N = Tr<V>::N;
    using M = typename Tr<V>::M;
    const V O = S<V>(1.0), Z = S<V>(0.0), H = S<V>(0.5), TW = S<V>(2.0);
    const double *p1[N], *p2[N], *pt[N];
    for (int i = 0; i < N; ++i) { p1[i] = j.r1 + 3 * idx[i]; p2[i] = j.r2 + 3 * idx[i]; pt[i] = j.tof + idx[i]; }
    V d[3], sum[3], r1[3], r2[3], h[3];
    for (int k = 0; k < 3; ++k) {
        r1[k] = Tr<V>::gather(p1, k); r2[k] = Tr<V>::gather(p2, k);
        d[k] = r2[k] - r1[k]; sum[k] = r1[k] + r2[k];
    }
    const V tof = Tr<V>::gather(pt, 0);
    V mu2 = S<V>(2.0 * j.mu), mu = mu2;
    if (mus) { for (int i = 0; i < N; ++i) pt[i] = mus + idx[i]; mu = Tr<V>::gather(pt, 0); mu2 = TW * mu; }
    const auto dot = [](const V* a, const V* b) GLAM_LAMBDA_AI { return fma_(a[0], b[0], fma_(a[1], b[1], a[2] * b[2])); };
    const V q1 = dot(r1, r1), q2 = dot(r2, r2), R1 = sqrt_(q1), R2 = sqrt_(q2), c = sqrt_(dot(d, d)), U = R1 + R2, s = H * (U + c);
    h[0] = diff_prod(r1[1], r2[2], r1[2], r2[1]);
    h[1] = diff_prod(r1[2], r2[0], r1[0], r2[2]);
    h[2] = diff_prod(r1[0], r2[1], r1[1], r2[0]);
    // R1 R2 +- r1.r2 without a subtraction: their product is |h|^2
    const V hn2 = dot(h, h), D = dot(r1, r2), big = fma_(R1, R2, abs_(D)), small = hn2 / big, is = O / s;
    const M obt = lt(D, Z);
    const V P = sel(obt, small, big), gap = sel(obt, big, small), rp = sqrt_(H * P), sg = copysign_(O, j.cw ? -h[2] : h[2]);
    g.lam = sg * (rp * is); g.s2 = c * is;
    g.l2 = g.lam * g.lam;  // selects the cell; 1 - s2 would do but for rounding, which can make it negative at 180 degrees
    const V sms = sqrt_(mu2 * s), gam = H * sms;
    g.T = (tof * is) * is * sms; g.iT = (s * s) / (tof * sms);
    // 1 +- rho, rho = (R2 - R1) / c, without cancellation: c^2 - (R2 - R1)^2 = 2 gap
    const V dn = dot(d, sum), den = U * c, w = den + abs_(dn), iw = O / (den * w), pb = w * w * iw, ps = TW * gap * U * U * iw;
    const M up = lt(Z, dn);
    const V pp = sel(up, pb, ps), pm = sel(up, ps, pb), iq = O / (q1 * q2), i1 = q2 * iq, i2 = q1 * iq, vt = gam * sg / (c * rp);
    const V a1 = gam * i1, a2 = gam * i2, b1 = vt * i1, b2 = vt * i2;
    const auto lin = [&](const V& xr, const V& yr, const V& b, const V* r, V* X, V* Y) GLAM_LAMBDA_AI {
        const V bl = b * g.lam;
        V k[3];
        k[0] = fma_(h[1], r[2], -(h[2] * r[1])); k[1] = fma_(h[2], r[0], -(h[0] * r[2])); k[2] = fma_(h[0], r[1], -(h[1] * r[0]));
        for (int i = 0; i < 3; ++i) { X[i] = fma_(bl, k[i], xr * r[i]); Y[i] = fma_(b, k[i], yr * r[i]); }
    };
    lin(-(a1 * pm), a1 * pp * g.lam, b1, r1, g.X1, g.Y1);
    lin(a2 * pp, -(a2 * pm * g.lam), b2, r2, g.X2, g.Y2);
    const double* kc = opaque(kC);
    // the magnitudes of kernel.hpp that need no scaling (false for NaN and infinities), and a usable plane
    g.ok = and_(and_(and_(lt(S<V>(0x1p-90), R1), lt(S<V>(0x1p-90), R2)), lt(s, S<V>(0x1p+90))), lt(S<V>(kc[cCol] * kc[cCol]) * (q1 * q2), hn2));
    if (mus) g.ok = and_(g.ok, and_(lt(S<V>(0x1p-200), mu), lt(mu, S<V>(0x1p+200))));
}
template <class V> GLAM_AI void lean_velocity(const Lean<V>& g, const V& x, V v1[3], V v2[3]) {
    const V lx = g.lam * x, y = sqrt_(fma_(lx, lx, g.s2));
    for (int k = 0; k < 3; ++k) { v1[k] = fma_(x, g.X1[k], y * g.Y1[k]); v2[k] = fma_(x, g.X2[k], y * g.Y2[k]); }
}

// v[0..2] of the lanes in good to rows idx[] of d
template <class V> GLAM_AI void put_rows(const V* v, const std::size_t* idx, unsigned good, double* d) {
    constexpr int N = Tr<V>::N;
#if defined(GLAM_SIMD_NEON)
    if constexpr (N > 1 && Same<V, Pack<D2, N / 2>>::value)
        if (GLAM_LIKELY(good == (1u << N) - 1)) {
            for (int k = 0; k < N / 2; ++k) {
                const float64x2_t x = v[0].a[k].v, y = v[1].a[k].v, z = v[2].a[k].v;
                double *p = d + 3 * idx[2 * k], *q = d + 3 * idx[2 * k + 1];
                vst1q_f64(p, vzip1q_f64(x, y)); vst1q_lane_f64(p + 2, z, 0);
                vst1q_f64(q, vzip2q_f64(x, y)); vst1q_lane_f64(q + 2, z, 1);
            }
            return;
        }
#endif
    double o[3][N];
    for (int k = 0; k < 3; ++k) Tr<V>::store(o[k], v[k]);
    for (int i = 0; i < N; ++i)
        if (good >> i & 1) for (int k = 0; k < 3; ++k) d[3 * idx[i] + k] = o[k][i];
}

// ------------------------------------------------------------------ zero revolutions
// The cell of (lambda, T), or null. Its double 7 is the smallest T it holds for.
GLAM_AI const double* find_zero(double lam, double l2, double s2, double T) {
    std::int64_t it = (bits_of(T) >> 49) - (std::int64_t)(1023 + kE0) * 8;
    it = it < 0 ? 0 : it;  // short flights: cells that reach down to T = 0
    std::int64_t ir = ((bits_of(s2) - bits_of(l2)) >> 50) - 4 * kR0;
    ir = ir < 0 ? 0 : ir > kNR / 2 - 1 ? kNR / 2 - 1 : ir;
    if ((std::uint64_t)it >= (std::uint64_t)kNT) return nullptr;
    const int k = zero_tab.idx[it * kNR + (lam < 0 ? ir : kNR - 1 - ir)];
    if (k == 0xFFFF) return nullptr;
    const double* c = zero_tab.cell + (std::size_t)k * kCell;
    return T > c[7] && T > 0x1p-100 ? c : nullptr;  // below, x ~ 1 / T can overflow; also refuses T <= 0
}
// T x = P w + base sigma^2, w = 1 or T^2
GLAM_AI double zero_num(const double* c, double lam, double s2, double T) {
    return fma1(cell_eval(c, lam, T), fma1(T * T, c[5], c[6]), c[4] * s2);
}
template <class V> GLAM_STEP V zero_x(const Lean<V>& g, unsigned& good) {
    constexpr int N = Tr<V>::N;
    double aL[N], aL2[N], aS[N], aT[N], x[N];
    const double* cp[N];
    Tr<V>::store(aL, g.lam); Tr<V>::store(aL2, g.l2); Tr<V>::store(aS, g.s2); Tr<V>::store(aT, g.T);
    for (int i = 0; i < N; ++i) {
        cp[i] = find_zero(aL[i], aL2[i], aS[i], aT[i]);
        if (!cp[i]) { cp[i] = zero_tab.cell; good &= ~(1u << i); }
    }
    for (int i = 0; i < N; ++i) x[i] = zero_num(cp[i], aL[i], aS[i], aT[i]);
    return Tr<V>::load(x) * g.iT;
}

// ------------------------------------------------------------------ M >= 1: the tables of one M
// tm and cell are null while an M >= 3 is still rare: then the one entry needed is reduced on the spot.
struct MView { const std::uint16_t* idx; const double *tm, *cell; int M; double T[kKMax]; };

GLAM_AI void mu_basis(int M, double* T) {  // Chebyshev polynomials of 1 / M on [0, 1/3]
    const double z = (2.0 * kM0 - M) / M;
    T[0] = 1; T[1] = z;
    for (int k = 2; k < mu_tab.K; ++k) T[k] = fma1(2 * z, T[k - 1], -T[k - 2]);
}
GLAM_AI void mu_tm(const double* T, int M, int q, double* o) {
    const int K = mu_tab.K;
    const double* s = mu_tab.tm + (std::size_t)q * (std::size_t)(2 + 10 * K);
    double a[10] = {};
    for (int k = K - 1; k >= 0; --k) for (int i = 0; i < 10; ++i) a[i] = fma1(s[2 + 10 * k + i], T[k], a[i]);
    o[0] = s[0]; o[1] = s[1];
    for (int i = 0; i < 10; ++i) o[2 + i] = a[i] * M;
}
GLAM_AI void mu_cell(const double* T, int q, double* o) {
    const int K = mu_tab.K, cnt[3] = {C0, C1, C2};
    std::memset(o, 0, kCell * sizeof(double));
    std::memcpy(o, mu_tab.head + 4 * q, 4 * sizeof(double));
    const std::uint8_t* len = mu_tab.len + (std::size_t)q * (std::size_t)(3 * K);
    const double *d = mu_tab.dat + mu_tab.at[q], *at[kKMax];
    for (int k = 0; k < K; ++k) { at[k] = d; for (int b = 0; b < 3; ++b) d += 4 * len[3 * k + b]; }
    for (int k = K - 1; k >= 0; --k) {
        const double e = T[k], *s = at[k];
        double* w = o + 8;
        for (int b = 0; b < 3; ++b) {
            const int c = 4 * len[3 * k + b];
            for (int i = 0; i < c; ++i) w[i] = fma1(s[i], e, w[i]);
            s += c; w += 4 * cnt[b];
        }
    }
}

// Reduced tables, about 0.7 MB each, are kept for the life of the process for at most kSlots values of M.
struct Hot { double *tm, *cell; };
struct Slot { int M; std::uint32_t uses; const Hot* hot; };
constexpr int kSlots = 32;
constexpr std::uint32_t kWarm = 2500;  // problems at one M before its tables are built
static Slot slots[kSlots];

static GLAM_NOINLINE const Hot* build_hot(int M) {  // null when there is no memory: M stays rare
    const std::size_t nt = 2 * kMB * kTm, nc = (std::size_t)mu_tab.n * kCell;
    unsigned char* raw = static_cast<unsigned char*>(std::malloc(sizeof(Hot) + (nt + nc) * sizeof(double) + 128));
    if (!raw) return nullptr;
    Hot* h = static_cast<Hot*>(static_cast<void*>(raw));
    unsigned char* p = raw + sizeof(Hot);
    p += (64 - reinterpret_cast<std::uintptr_t>(p) % 64) % 64;
    h->tm = static_cast<double*>(static_cast<void*>(p));  // nt is a multiple of 8, so the cells are aligned as well
    h->cell = h->tm + nt;
    double T[kKMax];
    mu_basis(M, T);
    for (int q = 0; q < 2 * kMB; ++q) mu_tm(T, M, q, h->tm + (std::size_t)q * kTm);
    for (int q = 0; q < mu_tab.n; ++q) mu_cell(T, q, h->cell + (std::size_t)q * kCell);
    return h;
}

GLAM_AI void m_view(int M, std::size_t n, MView& v) {  // n: problems about to be solved
    v.M = M;
    if (M < kM0) { const MTab& t = m_tab[M - 1]; v.idx = t.idx; v.tm = t.tm; v.cell = t.cell; return; }
    v.idx = mu_tab.idx; v.tm = nullptr; v.cell = nullptr;
    for (unsigned p = 0; p < 4; ++p) {  // the first M to reach a slot owns it; with none free, M stays rare
        Slot& s = slots[((unsigned)M + 7 * p) % kSlots];
        int m = load_int(&s.M);
        if (m == 0) { m = claim(&s.M, M); if (m == 0) m = M; }
        if (m != M) continue;
        const Hot* h = load_ptr(&s.hot);
        if (!h && load_count(&s.uses) < kWarm) {
            const std::uint32_t add = (std::uint32_t)(n < kWarm ? n : kWarm), was = add_count(&s.uses, add);
            if (was < kWarm && was + add >= kWarm) {  // exactly one thread crosses the line
                h = build_hot(M);
                store_ptr(&s.hot, h);
            }
        }
        if (h) { v.tm = h->tm; v.cell = h->cell; return; }
        break;
    }
    mu_basis(M, v.T);
}

// ------------------------------------------------------------------ M >= 1: the solver
GLAM_AI int lam_key(double lam, double l2, double s2) {
    std::int64_t ir = ((bits_of(s2) - bits_of(l2)) >> 50) - 4 * kMR0;
    ir = ir < 0 ? 0 : ir > kMB - 1 ? kMB - 1 : ir;
    return (int)(lam < 0 ? ir : 2 * kMB - 1 - ir);
}
GLAM_AI int h_bin(double h) { return h < 1.0 ? (int)(h * kMV) : kMV - 1; }  // h >= 0 or NaN
template <class V> GLAM_AI V poly10(const double* const* cp, const V& a) {
    const V a2 = a * a, a4 = a2 * a2;
    const auto G = [&](int i) GLAM_LAMBDA_AI { return Tr<V>::gather(cp, i + 2); };
    const auto q4 = [&](int i) GLAM_LAMBDA_AI { return fma_(fma_(G(i + 3), a, G(i + 2)), a2, fma_(G(i + 1), a, G(i))); };
    return fma_(fma_(fma_(G(9), a, G(8)), a4, q4(4)), a4, q4(0));
}

template <class V> struct Half { V h; unsigned good, none; int key[Tr<V>::N]; };
// h = sqrt(d / ((1 + c)(1 + c + c^2))), d = 1 - Tm/T, c = (Tm/T)^(1/3); h / sqrt(d) comes from half.bin
template <class V> GLAM_STEP void half_angle(const Lean<V>& g, const MView& m, Half<V>& o) {
    constexpr int N = Tr<V>::N;
    double aL[N], aL2[N], aS[N], aq[N], cold[N][kTm];
    const double* cp[N];
    Tr<V>::store(aL, g.lam); Tr<V>::store(aL2, g.l2); Tr<V>::store(aS, g.s2);
    for (int i = 0; i < N; ++i) {
        o.key[i] = lam_key(aL[i], aL2[i], aS[i]);
        if (GLAM_LIKELY(m.tm != nullptr)) cp[i] = m.tm + kTm * o.key[i];
        else { mu_tm(m.T, m.M, o.key[i], cold[i]); cp[i] = cold[i]; }
    }
    const V Tm = poly10<V>(cp, (g.lam - Tr<V>::gather(cp, 0)) * Tr<V>::gather(cp, 1));  // NaN outside the table
    const V d = (g.T - Tm) * g.iT, q = Tm * g.iT;
    Tr<V>::store(aq, q);
    for (int i = 0; i < N; ++i) {
        std::int64_t k = (bits_of(aq[i]) >> 48) - (std::int64_t)(1023 - kHalfOct) * 16;
        k = k < 0 ? 0 : k > kHalfCells ? kHalfCells : k;
        cp[i] = half_tab[k];
    }
    const auto G = [&](int i) GLAM_LAMBDA_AI { return Tr<V>::gather(cp, i + 1); };
    const V a = q - Tr<V>::gather(cp, 0), a2 = a * a, a4 = a2 * a2;
    const V f = fma_(a4, fma_(G(8), a4, fma_(a2, fma_(G(7), a, G(6)), fma_(G(5), a, G(4)))), fma_(a2, fma_(G(3), a, G(2)), fma_(G(1), a, G(0))));
    o.h = sqrt_(max_(d, S<V>(0.0))) * f;
    // closer than 1e-5 to the minimum time, x is too sensitive to T for this route
    o.good = Tr<V>::bits(and_(g.ok, and_(lt(S<V>(1e-5), d), lt(S<V>(0x1p-60), q))));
    o.none = Tr<V>::bits(and_(g.ok, lt(d, S<V>(-1e-12))));
}
// x on one branch; cold: room for the reduced cells
template <class V> GLAM_STEP V multi_root(const Lean<V>& g, const MView& m, const Half<V>& w, bool longp, unsigned& good, double (*cold)[kCell]) {
    constexpr int N = Tr<V>::N;
    double aL[N], ah[N];
    const double* cp[N];
    Tr<V>::store(aL, g.lam); Tr<V>::store(ah, w.h);
    const std::uint16_t* ix = m.idx + (longp ? 2 * kMB * kMV : 0);
    for (int i = 0; i < N; ++i) {
        int k = ix[w.key[i] * kMV + h_bin(ah[i])];
        if (k == 0xFFFF) { k = 0; good &= ~(1u << i); }
        if (GLAM_LIKELY(m.cell != nullptr)) cp[i] = m.cell + (std::size_t)k * kCell;
        else { mu_cell(m.T, k, cold[i]); cp[i] = cold[i]; }
    }
    return cell_evals<V>(cp, aL, ah);
}

// ------------------------------------------------------------------ drivers
// m: tables of j.rev, null for zero revolutions. Problems the tables do not cover go to solve_lanes of kernel.hpp.
template <class V> GLAM_AI void solve_direct(const Job& j, const std::size_t* idx, const MView* m) {
    constexpr int N = Tr<V>::N;
    Lean<V> g;
    lean_geometry(j, idx, g);
    unsigned good, none = 0;
    V x, v1[3], v2[3];
    if (m) {
        Half<V> w;
        alignas(64) double cold[N][kCell];
        half_angle(g, *m, w);
        good = w.good; none = w.none;
        x = multi_root(g, *m, w, j.branch > 0, good, cold);
    } else {
        good = Tr<V>::bits(g.ok);
        x = zero_x(g, good);
    }
    lean_velocity(g, x, v1, v2);
    if (GLAM_LIKELY(good == (unsigned)((1ull << N) - 1))) {
        put_rows(v1, idx, good, j.v1); put_rows(v2, idx, good, j.v2);
        for (int i = 0; i < N; ++i) j.status[idx[i]] = 0;
        return;
    }
    put_rows(v1, idx, good, j.v1); put_rows(v2, idx, good, j.v2);
    for (int i = 0; i < N; ++i) {
        if (good >> i & 1) j.status[idx[i]] = 0;
        else if (none >> i & 1) j.status[idx[i]] = 1;
        else solve_lanes<D1>(j, idx + i);
    }
}

// As solve_range_as of kernel.hpp: a short last group is filled up with copies of the last problem
template <class V> static void direct_range(const Job& j, std::size_t lo, std::size_t hi) {
    if (j.normal) return solve_range_as<V>(j, lo, hi);  // reference normals are left to the kernel
    constexpr std::size_t N = (std::size_t)Tr<V>::N;
    std::size_t idx[N];
    MView m;
    if (j.rev) m_view(j.rev, hi - lo, m);
    for (std::size_t i = lo; i < hi; i += N) {
        for (std::size_t k = 0; k < N; ++k) idx[k] = i + k < hi ? i + k : hi - 1;
        if (j.rev) solve_direct<V>(j, idx, &m); else solve_direct<V>(j, idx, nullptr);
    }
}

template <class V, bool Both>
GLAM_AI void solve_rows(const Job& j, const double* mus, const std::size_t* idx, const MView& m, double* w1, double* w2) {
    constexpr int N = Tr<V>::N, B = Both ? 2 : 1;
    Lean<V> g;
    lean_geometry(j, idx, g, mus);
    unsigned good, none = 0;
    V x[B];
    if (!Both && j.rev == 0) {
        good = Tr<V>::bits(g.ok);
        x[0] = zero_x(g, good);
    } else {
        Half<V> w;
        alignas(64) double cold[B][N][kCell];
        half_angle(g, m, w);
        good = w.good; none = w.none;
        for (int b = 0; b < B; ++b) x[b] = multi_root(g, m, w, Both ? b == 1 : j.branch > 0, good, cold[b]);
    }
    for (int b = 0; b < B; ++b) {
        V v1[3], v2[3];
        lean_velocity(g, x[b], v1, v2);
        put_rows(v1, idx, good, b ? w1 : j.v1); put_rows(v2, idx, good, b ? w2 : j.v2);
    }
    for (int i = 0; i < N; ++i) j.status[idx[i]] = (good >> i & 1) ? 0 : (none >> i & 1) ? 1 : -1;
}
template <class V, bool Both>
static void rows_range(const Job& j, const double* mus, const std::uint32_t* list, std::size_t n, double* w1, double* w2) {
    constexpr std::size_t N = (std::size_t)Tr<V>::N;
    std::size_t idx[N];
    MView m;
    if (j.rev) m_view(j.rev, n, m);
    for (std::size_t i = 0; i < n; i += N) {
        if (N > 1 && i + 1 == n) {
            idx[0] = list ? list[i] : i;
            solve_rows<D1, Both>(j, mus, idx, m, w1, w2);
            break;
        }
        for (std::size_t k = 0; k < N; ++k) { const std::size_t q = i + k < n ? i + k : n - 1; idx[k] = list ? list[q] : q; }
        solve_rows<V, Both>(j, mus, idx, m, w1, w2);
    }
}

static bool open_tables() {
    const unsigned char* z = GLAM_FILE(glam_table_zero, 16);
    const int* h = ints(z);  // n, W, E0, E1, R0, R1, blocks, 0, block sizes[4]
    if (h[1] != kCell || h[2] != kE0 || (h[3] - h[2]) * 8 != kNT || h[4] != kR0 || (h[5] - h[4]) * 8 != kNR || h[8] != C0 || h[9] != C1 || h[10] != C2) return false;
    zero_tab.idx = shorts(z + 48);
    zero_tab.cell = dbls(z + 48 + 2 * kNT * kNR);
    const std::size_t nidx = 4 * kMB * kMV;
    const unsigned char* file[2] = {GLAM_FILE(glam_table_m1, 32), GLAM_FILE(glam_table_m2, 32)};
    for (int i = 0; i < 2; ++i) {
        h = ints(file[i]);  // n, W, R0, NB, NV, entries of Tm, M, block sizes
        if (h[1] != kCell || h[2] != kMR0 || h[3] != kMB || h[4] != kMV || h[5] != 2 * kMB || h[6] != i + 1 || h[7] != (C0 << 16 | C1 << 8 | C2)) return false;
        m_tab[i].idx = shorts(file[i] + 32);
        m_tab[i].tm = dbls(file[i] + 32 + 2 * nidx);
        m_tab[i].cell = m_tab[i].tm + 2 * kMB * kTm;
    }
    const unsigned char* p = GLAM_FILE(glam_table_m3, 32);
    h = ints(p);  // n, blocks, R0, NB, NV, K, first M, 0
    if (h[1] != 3 || h[2] != kMR0 || h[3] != kMB || h[4] != kMV || h[5] < 2 || h[5] > kKMax || h[6] != kM0) return false;
    SharedTab& t = mu_tab;
    t.n = h[0]; t.K = h[5];
    const std::size_t n = (std::size_t)t.n, nlen = n * (std::size_t)(3 * t.K);
    t.idx = shorts(p + 32);
    t.tm = dbls(p + 32 + 2 * nidx);
    t.head = t.tm + (std::size_t)(2 * kMB) * (std::size_t)(2 + 10 * t.K);
    const void* after = t.head + 4 * n;
    t.len = static_cast<const std::uint8_t*>(after);
    if (nlen % 8) return false;  // the coefficients would not be aligned
    after = t.len + nlen;
    t.dat = static_cast<const double*>(after);
    static std::uint32_t at[4096];  // start of each cell in dat
    if (n > 4096) return false;
    t.at = at;
    std::uint32_t o = 0;
    const int most[3] = {C0, C1, C2};
    for (std::size_t q = 0; q < n; ++q) {
        at[q] = o;
        for (int k = 0; k < 3 * t.K; ++k) {
            const int c = t.len[q * (std::size_t)(3 * t.K) + (std::size_t)k];
            if (c > most[k % 3]) return false;
            o += 4u * (std::uint32_t)c;
        }
    }
    half_tab = static_cast<const double (*)[10]>(static_cast<const void*>(GLAM_FILE(glam_table_half, 0)));
    return true;
}
}  // inline namespace

bool direct_init() { return open_tables(); }
void direct_batch(const Job& j, std::size_t lo, std::size_t hi) { direct_range<Wide>(j, lo, hi); }
void direct_one(const Job& j, std::size_t lo, std::size_t hi) { direct_range<D1>(j, lo, hi); }

int direct_pair(const Job& j, double* o) {
    if (j.normal || j.rev < 1) return -1;
    MView m;
    m_view(j.rev, 1, m);
    const std::size_t zero = 0;
    Lean<D1> g;
    Half<D1> w;
    lean_geometry(j, &zero, g);
    half_angle(g, m, w);
    if (w.none) return 1;
    if (!w.good) return -1;
    unsigned good = 1;
    alignas(64) double cold[2][1][kCell];
    double x[2];
    for (int b = 0; b < 2; ++b) x[b] = multi_root(g, m, w, b == 1, good, cold[b]).v;
    if (!good) return -1;
#if defined(GLAM_SIMD_NEON)
    using V = D2;
#else
    using V = D4;
#endif
    double xx[Tr<V>::N];
    for (int i = 0; i < Tr<V>::N; ++i) xx[i] = x[i & 1];
    Lean<V> G;
    const auto s = [](const D1& q) GLAM_LAMBDA_AI { return S<V>(q.v); };
    for (int k = 0; k < 3; ++k) { G.X1[k] = s(g.X1[k]); G.Y1[k] = s(g.Y1[k]); G.X2[k] = s(g.X2[k]); G.Y2[k] = s(g.Y2[k]); }
    G.lam = s(g.lam); G.s2 = s(g.s2);
    V v1[3], v2[3];
    lean_velocity(G, Tr<V>::load(xx), v1, v2);
    double t[Tr<V>::N];
    for (int k = 0; k < 3; ++k) {
        Tr<V>::store(t, v1[k]); o[k] = t[0]; o[6 + k] = t[1];
        Tr<V>::store(t, v2[k]); o[3 + k] = t[0]; o[9 + k] = t[1];
    }
    return 0;
}

void direct_rows(const Job& j, const double* mus, const std::uint32_t* list, std::size_t n, double* w1, double* w2) {
    if (w1) rows_range<Wide, true>(j, mus, list, n, w1, w2);
    else rows_range<Wide, false>(j, mus, list, n, nullptr, nullptr);
}
}  // namespace kernel
}  // namespace glam

#else  // built without the tables (GLAM_DIRECT=OFF): the C library uses glam_isa.cpp

namespace glam {
namespace kernel {
bool direct_init() { return false; }
void direct_batch(const Job&, std::size_t, std::size_t) {}
void direct_one(const Job&, std::size_t, std::size_t) {}
int direct_pair(const Job&, double*) { return -1; }
void direct_rows(const Job&, const double*, const std::uint32_t*, std::size_t, double*, double*) {}
}  // namespace kernel
}  // namespace glam
#endif
