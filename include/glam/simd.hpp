// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Minimal vector types for the kernel in kernel.hpp: one lane, NEON (2), AVX2+FMA (4), AVX-512 (8),
// and Pack<B, K>, K interleaved registers. Everything here needs hardware fused multiply-add.
//
// GLAM_KERNEL_NS names the inline namespace, so that translation units compiled for different
// instruction sets can be linked into one library (src/batch_isa.cpp).
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>

#if !defined(GLAM_NO_HW_FMA) && !defined(GLAM_ABL_KERNEL) && (defined(__FMA__) || defined(__aarch64__) || defined(_M_ARM64) || \
                                 (defined(_MSC_VER) && defined(__AVX2__)))
#define GLAM_KERNEL 1
#endif

#ifdef GLAM_KERNEL
#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#define GLAM_SIMD_NEON 1
#elif defined(__AVX2__)
#include <immintrin.h>
#define GLAM_SIMD_AVX2 1
#if defined(GLAM_ENABLE_AVX512) && defined(__AVX512F__) && defined(__AVX512DQ__)  // not yet run on hardware
#define GLAM_SIMD_AVX512 1
#endif
#endif

#ifndef GLAM_KERNEL_NS
#define GLAM_KERNEL_NS native
#endif
#if defined(_MSC_VER) && !defined(__clang__)
#define GLAM_AI static __forceinline
// The large steps stay functions of their own: inlined into one, Microsoft's compiler needs minutes and makes slower code.
#define GLAM_STEP static __declspec(noinline)
#define GLAM_LAMBDA_AI
#else
#define GLAM_AI static inline __attribute__((always_inline))
#define GLAM_STEP GLAM_AI
#define GLAM_LAMBDA_AI __attribute__((always_inline))
#endif

namespace glam {
namespace kernel {
inline namespace GLAM_KERNEL_NS {

template <class V> struct Tr;  // traits: mask type M, lanes N, load/store/gather, bit tricks

constexpr std::uint64_t kIcbrtMagic = 0x553ef0ff289dd796ull;  // bits of q^(-1/3) ~ magic - bits(q)/3
constexpr std::uint64_t kSqrtHalf = 0x3fe6a09e667f3bcdull;    // bits of sqrt(1/2)

// q^(-1/3) from the high 32 bits: magic - bits/3, in double arithmetic that is exact and identical
// in every version below (kTwo52 + n has the integer n in its low bits)
constexpr double kTwo52 = 4503599627370496.0, kIcbrtC = (double)(kIcbrtMagic >> 32) + kTwo52;

// ------------------------------------------------------------------ one lane
// A wrapper rather than plain double: compilers contract a * b + c into a fused operation within an
// expression on double, but not across these operators, so one lane performs exactly the operations of
// the vector versions and a problem gives the same bits alone and in a batch (GCC: -ffp-contract=off).
struct D1 { double v; };
GLAM_AI D1 operator+(D1 a, D1 b) { return {a.v + b.v}; }
GLAM_AI D1 operator-(D1 a, D1 b) { return {a.v - b.v}; }
GLAM_AI D1 operator*(D1 a, D1 b) { return {a.v * b.v}; }
GLAM_AI D1 operator/(D1 a, D1 b) { return {a.v / b.v}; }
GLAM_AI D1 operator-(D1 a) { return {-a.v}; }
// Microsoft's compiler calls a function for std::fma, even with /arch:AVX2
GLAM_AI double fma1(double a, double b, double c) {
#if defined(_MSC_VER) && !defined(__clang__) && defined(GLAM_SIMD_AVX2)
    return _mm_cvtsd_f64(_mm_fmadd_sd(_mm_set_sd(a), _mm_set_sd(b), _mm_set_sd(c)));
#else
    return std::fma(a, b, c);
#endif
}
GLAM_AI D1 fma_(D1 a, D1 b, D1 c) { return {fma1(a.v, b.v, c.v)}; }
GLAM_AI D1 fnma_(D1 a, D1 b, D1 c) { return {fma1(-a.v, b.v, c.v)}; }  // c - a b
// Not std::sqrt: unless told otherwise, GCC and Clang on Linux follow it with a test and a library call for errno.
#if defined(GLAM_SIMD_NEON)
GLAM_AI D1 sqrt_(D1 a) { return {vget_lane_f64(vsqrt_f64(vdup_n_f64(a.v)), 0)}; }
#elif defined(GLAM_SIMD_AVX2)
GLAM_AI D1 sqrt_(D1 a) { const __m128d x = _mm_set_sd(a.v); return {_mm_cvtsd_f64(_mm_sqrt_sd(x, x))}; }
#else
GLAM_AI D1 sqrt_(D1 a) { return {std::sqrt(a.v)}; }
#endif
GLAM_AI D1 abs_(D1 a) { return {std::fabs(a.v)}; }
GLAM_AI D1 max_(D1 a, D1 b) { return {a.v > b.v ? a.v : b.v}; }
GLAM_AI D1 min_(D1 a, D1 b) { return {a.v < b.v ? a.v : b.v}; }
GLAM_AI D1 copysign_(D1 m, D1 s) { return {std::copysign(m.v, s.v)}; }
// Compilers may turn the conditional expression into jumps, one per sign of lambda and x, that cannot be predicted
// (up to 20% of a solve). A bitwise select keeps the code straight; the result is the same. Clang on ARM does so by itself.
#ifndef GLAM_SEL_BLEND
#if defined(__GNUC__) && (defined(GLAM_SIMD_AVX2) || !defined(__clang__))
#define GLAM_SEL_BLEND 1
#else
#define GLAM_SEL_BLEND 0
#endif
#endif
#if GLAM_SEL_BLEND && defined(GLAM_SIMD_NEON)
GLAM_AI D1 sel(bool m, D1 a, D1 b) {
    return {vget_lane_f64(vbsl_f64(vdup_n_u64(0 - (std::uint64_t)m), vdup_n_f64(a.v), vdup_n_f64(b.v)), 0)};
}
#elif GLAM_SEL_BLEND && defined(GLAM_SIMD_AVX2)
GLAM_AI D1 sel(bool m, D1 a, D1 b) {
    const __m128d k = _mm_castsi128_pd(_mm_cvtsi64_si128(-(long long)m));
    return {_mm_cvtsd_f64(_mm_blendv_pd(_mm_set_sd(b.v), _mm_set_sd(a.v), k))};
}
#else
GLAM_AI D1 sel(bool m, D1 a, D1 b) { return {m ? a.v : b.v}; }
#endif
GLAM_AI bool lt(D1 a, D1 b) { return a.v < b.v; }
GLAM_AI bool le(D1 a, D1 b) { return a.v <= b.v; }
GLAM_AI bool and_(bool a, bool b) { return a & b; }
GLAM_AI bool or_(bool a, bool b) { return a | b; }
GLAM_AI bool not_(bool a) { return !a; }
template <> struct Tr<D1> {
    using M = bool;
    static constexpr int N = 1;
    GLAM_AI D1 set(double a) { return {a}; }
    GLAM_AI D1 load(const double* p) { return {*p}; }
    GLAM_AI void store(double* p, D1 v) { *p = v.v; }
    GLAM_AI unsigned bits(bool m) { return m; }
    GLAM_AI D1 gather(const double* const* p, int i) { return {p[0][i]}; }
    GLAM_AI D1 gatherf(const float* const* p, int i) { return {p[0][i]}; }
    GLAM_AI D1 icbrt0(D1 q) {
        std::uint64_t b;
        std::memcpy(&b, &q.v, 8);
        const double r = fma1(-(double)(b >> 32), 1.0 / 3, kIcbrtC);
        std::memcpy(&b, &r, 8);
        b <<= 32;
        std::memcpy(&q.v, &b, 8);
        return q;
    }
    // a = m 2^e with m in [sqrt(1/2), sqrt(2))
    GLAM_AI void split(D1 a, D1& m, D1& e) {
        std::uint64_t b;
        std::memcpy(&b, &a.v, 8);
        const std::int64_t k = (std::int64_t)(b - kSqrtHalf) >> 52;
        b -= (std::uint64_t)k << 52;
        std::memcpy(&m.v, &b, 8);
        e.v = (double)k;
    }
};

#ifdef GLAM_SIMD_NEON
struct D2 { float64x2_t v; };
struct M2 { uint64x2_t v; };
GLAM_AI D2 operator+(D2 a, D2 b) { return {vaddq_f64(a.v, b.v)}; }
GLAM_AI D2 operator-(D2 a, D2 b) { return {vsubq_f64(a.v, b.v)}; }
GLAM_AI D2 operator*(D2 a, D2 b) { return {vmulq_f64(a.v, b.v)}; }
GLAM_AI D2 operator/(D2 a, D2 b) { return {vdivq_f64(a.v, b.v)}; }
GLAM_AI D2 operator-(D2 a) { return {vnegq_f64(a.v)}; }
GLAM_AI D2 fma_(D2 a, D2 b, D2 c) { return {vfmaq_f64(c.v, a.v, b.v)}; }
GLAM_AI D2 fnma_(D2 a, D2 b, D2 c) { return {vfmsq_f64(c.v, a.v, b.v)}; }
GLAM_AI D2 sqrt_(D2 a) { return {vsqrtq_f64(a.v)}; }
GLAM_AI D2 abs_(D2 a) { return {vabsq_f64(a.v)}; }
GLAM_AI D2 max_(D2 a, D2 b) { return {vmaxq_f64(a.v, b.v)}; }
GLAM_AI D2 min_(D2 a, D2 b) { return {vminq_f64(a.v, b.v)}; }
GLAM_AI D2 copysign_(D2 m, D2 s) { return {vbslq_f64(vdupq_n_u64(0x8000000000000000ull), s.v, m.v)}; }
GLAM_AI D2 sel(M2 m, D2 a, D2 b) { return {vbslq_f64(m.v, a.v, b.v)}; }
GLAM_AI M2 lt(D2 a, D2 b) { return {vcltq_f64(a.v, b.v)}; }
GLAM_AI M2 le(D2 a, D2 b) { return {vcleq_f64(a.v, b.v)}; }
GLAM_AI M2 and_(M2 a, M2 b) { return {vandq_u64(a.v, b.v)}; }
GLAM_AI M2 or_(M2 a, M2 b) { return {vorrq_u64(a.v, b.v)}; }
GLAM_AI M2 not_(M2 a) { return {vreinterpretq_u64_u32(vmvnq_u32(vreinterpretq_u32_u64(a.v)))}; }
template <> struct Tr<D2> {
    using M = M2;
    static constexpr int N = 2;
    GLAM_AI D2 set(double a) { return {vdupq_n_f64(a)}; }
    GLAM_AI D2 load(const double* p) { return {vld1q_f64(p)}; }
    GLAM_AI void store(double* p, D2 v) { vst1q_f64(p, v.v); }
    GLAM_AI unsigned bits(M2 m) { return (unsigned)((vgetq_lane_u64(m.v, 0) & 1) | (vgetq_lane_u64(m.v, 1) & 2)); }
    GLAM_AI D2 gather(const double* const* p, int i) { return {vcombine_f64(vld1_f64(p[0] + i), vld1_f64(p[1] + i))}; }
    GLAM_AI D2 gatherf(const float* const* p, int i) {
        float32x2_t f = vld1_dup_f32(p[0] + i);
        return {vcvt_f64_f32(vld1_lane_f32(p[1] + i, f, 1))};
    }
    GLAM_AI D2 icbrt0(D2 q) {
        const float64x2_t h = vcvtq_f64_u64(vshrq_n_u64(vreinterpretq_u64_f64(q.v), 32));
        const float64x2_t r = vfmsq_f64(vdupq_n_f64(kIcbrtC), h, vdupq_n_f64(1.0 / 3));
        return {vreinterpretq_f64_u64(vshlq_n_u64(vreinterpretq_u64_f64(r), 32))};
    }
    GLAM_AI void split(D2 a, D2& m, D2& e) {
        const uint64x2_t b = vreinterpretq_u64_f64(a.v);
        const int64x2_t k = vshrq_n_s64(vreinterpretq_s64_u64(vsubq_u64(b, vdupq_n_u64(kSqrtHalf))), 52);
        m.v = vreinterpretq_f64_u64(vsubq_u64(b, vreinterpretq_u64_s64(vshlq_n_s64(k, 52))));
        e.v = vcvtq_f64_s64(k);
    }
};
#endif

#ifdef GLAM_SIMD_AVX2
struct D4 { __m256d v; };
struct M4 { __m256d v; };
GLAM_AI D4 operator+(D4 a, D4 b) { return {_mm256_add_pd(a.v, b.v)}; }
GLAM_AI D4 operator-(D4 a, D4 b) { return {_mm256_sub_pd(a.v, b.v)}; }
GLAM_AI D4 operator*(D4 a, D4 b) { return {_mm256_mul_pd(a.v, b.v)}; }
GLAM_AI D4 operator/(D4 a, D4 b) { return {_mm256_div_pd(a.v, b.v)}; }
GLAM_AI D4 operator-(D4 a) { return {_mm256_xor_pd(a.v, _mm256_set1_pd(-0.0))}; }
GLAM_AI D4 fma_(D4 a, D4 b, D4 c) { return {_mm256_fmadd_pd(a.v, b.v, c.v)}; }
GLAM_AI D4 fnma_(D4 a, D4 b, D4 c) { return {_mm256_fnmadd_pd(a.v, b.v, c.v)}; }
GLAM_AI D4 sqrt_(D4 a) { return {_mm256_sqrt_pd(a.v)}; }
GLAM_AI D4 abs_(D4 a) { return {_mm256_andnot_pd(_mm256_set1_pd(-0.0), a.v)}; }
GLAM_AI D4 max_(D4 a, D4 b) { return {_mm256_max_pd(a.v, b.v)}; }
GLAM_AI D4 min_(D4 a, D4 b) { return {_mm256_min_pd(a.v, b.v)}; }
GLAM_AI D4 copysign_(D4 m, D4 s) {
    const __m256d z = _mm256_set1_pd(-0.0);
    return {_mm256_or_pd(_mm256_andnot_pd(z, m.v), _mm256_and_pd(z, s.v))};
}
GLAM_AI D4 sel(M4 m, D4 a, D4 b) { return {_mm256_blendv_pd(b.v, a.v, m.v)}; }
GLAM_AI M4 lt(D4 a, D4 b) { return {_mm256_cmp_pd(a.v, b.v, _CMP_LT_OQ)}; }
GLAM_AI M4 le(D4 a, D4 b) { return {_mm256_cmp_pd(a.v, b.v, _CMP_LE_OQ)}; }
GLAM_AI M4 and_(M4 a, M4 b) { return {_mm256_and_pd(a.v, b.v)}; }
GLAM_AI M4 or_(M4 a, M4 b) { return {_mm256_or_pd(a.v, b.v)}; }
GLAM_AI M4 not_(M4 a) { return {_mm256_xor_pd(a.v, _mm256_castsi256_pd(_mm256_set1_epi64x(-1)))}; }
template <> struct Tr<D4> {
    using M = M4;
    static constexpr int N = 4;
    GLAM_AI D4 set(double a) { return {_mm256_set1_pd(a)}; }
    GLAM_AI D4 load(const double* p) { return {_mm256_loadu_pd(p)}; }
    GLAM_AI void store(double* p, D4 v) { _mm256_storeu_pd(p, v.v); }
    GLAM_AI unsigned bits(M4 m) { return (unsigned)_mm256_movemask_pd(m.v); }
    GLAM_AI D4 gather(const double* const* p, int i) {
        const __m128d a = _mm_loadh_pd(_mm_load_sd(p[0] + i), p[1] + i), b = _mm_loadh_pd(_mm_load_sd(p[2] + i), p[3] + i);
        return {_mm256_insertf128_pd(_mm256_castpd128_pd256(a), b, 1)};
    }
    GLAM_AI D4 gatherf(const float* const* p, int i) { return {_mm256_cvtps_pd(_mm_setr_ps(p[0][i], p[1][i], p[2][i], p[3][i]))}; }
    GLAM_AI D4 icbrt0(D4 q) {
        const __m256i two52 = _mm256_set1_epi64x(0x4330000000000000ll);
        const __m256i hi = _mm256_srli_epi64(_mm256_castpd_si256(q.v), 32);
        const __m256d h = _mm256_sub_pd(_mm256_castsi256_pd(_mm256_or_si256(hi, two52)), _mm256_castsi256_pd(two52));
        const __m256d r = _mm256_fnmadd_pd(h, _mm256_set1_pd(1.0 / 3), _mm256_set1_pd(kIcbrtC));
        return {_mm256_castsi256_pd(_mm256_slli_epi64(_mm256_castpd_si256(r), 32))};
    }
    GLAM_AI void split(D4 a, D4& m, D4& e) {
        const __m256i b = _mm256_castpd_si256(a.v), d = _mm256_sub_epi64(b, _mm256_set1_epi64x((long long)kSqrtHalf));
        // arithmetic shift by 52: bias, logical shift, unbias (the biased value also gives e as a double)
        const __m256i kb = _mm256_srli_epi64(_mm256_add_epi64(d, _mm256_set1_epi64x(0x4000000000000000ll)), 52);  // k + 1024
        m.v = _mm256_castsi256_pd(_mm256_sub_epi64(b, _mm256_slli_epi64(_mm256_sub_epi64(kb, _mm256_set1_epi64x(1024)), 52)));
        const __m256i two52 = _mm256_set1_epi64x(0x4330000000000000ll);
        e.v = _mm256_sub_pd(_mm256_castsi256_pd(_mm256_or_si256(kb, two52)), _mm256_set1_pd(4503599627370496.0 + 1024.0));
    }
};
#endif

#ifdef GLAM_SIMD_AVX512
struct D8 { __m512d v; };
struct M8 { __mmask8 v; };
GLAM_AI D8 operator+(D8 a, D8 b) { return {_mm512_add_pd(a.v, b.v)}; }
GLAM_AI D8 operator-(D8 a, D8 b) { return {_mm512_sub_pd(a.v, b.v)}; }
GLAM_AI D8 operator*(D8 a, D8 b) { return {_mm512_mul_pd(a.v, b.v)}; }
GLAM_AI D8 operator/(D8 a, D8 b) { return {_mm512_div_pd(a.v, b.v)}; }
GLAM_AI D8 operator-(D8 a) { return {_mm512_xor_pd(a.v, _mm512_set1_pd(-0.0))}; }
GLAM_AI D8 fma_(D8 a, D8 b, D8 c) { return {_mm512_fmadd_pd(a.v, b.v, c.v)}; }
GLAM_AI D8 fnma_(D8 a, D8 b, D8 c) { return {_mm512_fnmadd_pd(a.v, b.v, c.v)}; }
GLAM_AI D8 sqrt_(D8 a) { return {_mm512_sqrt_pd(a.v)}; }
GLAM_AI D8 abs_(D8 a) { return {_mm512_andnot_pd(_mm512_set1_pd(-0.0), a.v)}; }
GLAM_AI D8 max_(D8 a, D8 b) { return {_mm512_max_pd(a.v, b.v)}; }
GLAM_AI D8 min_(D8 a, D8 b) { return {_mm512_min_pd(a.v, b.v)}; }
GLAM_AI D8 copysign_(D8 m, D8 s) {
    const __m512d z = _mm512_set1_pd(-0.0);
    return {_mm512_or_pd(_mm512_andnot_pd(z, m.v), _mm512_and_pd(z, s.v))};
}
GLAM_AI D8 sel(M8 m, D8 a, D8 b) { return {_mm512_mask_blend_pd(m.v, b.v, a.v)}; }
GLAM_AI M8 lt(D8 a, D8 b) { return {_mm512_cmp_pd_mask(a.v, b.v, _CMP_LT_OQ)}; }
GLAM_AI M8 le(D8 a, D8 b) { return {_mm512_cmp_pd_mask(a.v, b.v, _CMP_LE_OQ)}; }
GLAM_AI M8 and_(M8 a, M8 b) { return {(__mmask8)(a.v & b.v)}; }
GLAM_AI M8 or_(M8 a, M8 b) { return {(__mmask8)(a.v | b.v)}; }
GLAM_AI M8 not_(M8 a) { return {(__mmask8)~a.v}; }
template <> struct Tr<D8> {
    using M = M8;
    static constexpr int N = 8;
    GLAM_AI D8 set(double a) { return {_mm512_set1_pd(a)}; }
    GLAM_AI D8 load(const double* p) { return {_mm512_loadu_pd(p)}; }
    GLAM_AI void store(double* p, D8 v) { _mm512_storeu_pd(p, v.v); }
    GLAM_AI unsigned bits(M8 m) { return m.v; }
    GLAM_AI D8 gather(const double* const* p, int i) {
        return {_mm512_setr_pd(p[0][i], p[1][i], p[2][i], p[3][i], p[4][i], p[5][i], p[6][i], p[7][i])};
    }
    GLAM_AI D8 gatherf(const float* const* p, int i) {
        return {_mm512_cvtps_pd(_mm256_setr_ps(p[0][i], p[1][i], p[2][i], p[3][i], p[4][i], p[5][i], p[6][i], p[7][i]))};
    }
    GLAM_AI D8 icbrt0(D8 q) {
        const __m512d h = _mm512_cvtepu64_pd(_mm512_srli_epi64(_mm512_castpd_si512(q.v), 32));
        const __m512d r = _mm512_fnmadd_pd(h, _mm512_set1_pd(1.0 / 3), _mm512_set1_pd(kIcbrtC));
        return {_mm512_castsi512_pd(_mm512_slli_epi64(_mm512_castpd_si512(r), 32))};
    }
    GLAM_AI void split(D8 a, D8& m, D8& e) {
        const __m512i b = _mm512_castpd_si512(a.v);
        const __m512i k = _mm512_srai_epi64(_mm512_sub_epi64(b, _mm512_set1_epi64((long long)kSqrtHalf)), 52);
        m.v = _mm512_castsi512_pd(_mm512_sub_epi64(b, _mm512_slli_epi64(k, 52)));
        e.v = _mm512_cvtepi64_pd(k);
    }
};
#endif

// ------------------------------------------------------------------ K interleaved registers
// One solve is a long dependency chain, so a single register leaves most of the core idle.
// Interleaving K independent solves fills it.
template <class B, int K> struct Pack { B a[K]; };
template <class B, int K> struct PackM { typename Tr<B>::M a[K]; };
#define GLAM_PK template <class B, int K> GLAM_AI
#define GLAM_FORK for (int i = 0; i < K; ++i)
#define GLAM_PK2(ret, name) \
    GLAM_PK ret<B, K> name(const Pack<B, K>& x, const Pack<B, K>& y) { ret<B, K> r; GLAM_FORK r.a[i] = name(x.a[i], y.a[i]); return r; }
GLAM_PK Pack<B, K> operator+(const Pack<B, K>& x, const Pack<B, K>& y) { Pack<B, K> r; GLAM_FORK r.a[i] = x.a[i] + y.a[i]; return r; }
GLAM_PK Pack<B, K> operator-(const Pack<B, K>& x, const Pack<B, K>& y) { Pack<B, K> r; GLAM_FORK r.a[i] = x.a[i] - y.a[i]; return r; }
GLAM_PK Pack<B, K> operator*(const Pack<B, K>& x, const Pack<B, K>& y) { Pack<B, K> r; GLAM_FORK r.a[i] = x.a[i] * y.a[i]; return r; }
GLAM_PK Pack<B, K> operator/(const Pack<B, K>& x, const Pack<B, K>& y) { Pack<B, K> r; GLAM_FORK r.a[i] = x.a[i] / y.a[i]; return r; }
GLAM_PK Pack<B, K> operator-(const Pack<B, K>& x) { Pack<B, K> r; GLAM_FORK r.a[i] = -x.a[i]; return r; }
GLAM_PK Pack<B, K> sqrt_(const Pack<B, K>& x) { Pack<B, K> r; GLAM_FORK r.a[i] = sqrt_(x.a[i]); return r; }
GLAM_PK Pack<B, K> abs_(const Pack<B, K>& x) { Pack<B, K> r; GLAM_FORK r.a[i] = abs_(x.a[i]); return r; }
GLAM_PK Pack<B, K> fma_(const Pack<B, K>& x, const Pack<B, K>& y, const Pack<B, K>& z) { Pack<B, K> r; GLAM_FORK r.a[i] = fma_(x.a[i], y.a[i], z.a[i]); return r; }
GLAM_PK Pack<B, K> fnma_(const Pack<B, K>& x, const Pack<B, K>& y, const Pack<B, K>& z) { Pack<B, K> r; GLAM_FORK r.a[i] = fnma_(x.a[i], y.a[i], z.a[i]); return r; }
GLAM_PK2(Pack, max_) GLAM_PK2(Pack, min_) GLAM_PK2(Pack, copysign_) GLAM_PK2(PackM, lt) GLAM_PK2(PackM, le)
GLAM_PK Pack<B, K> sel(const PackM<B, K>& m, const Pack<B, K>& x, const Pack<B, K>& y) { Pack<B, K> r; GLAM_FORK r.a[i] = sel(m.a[i], x.a[i], y.a[i]); return r; }
GLAM_PK PackM<B, K> and_(const PackM<B, K>& x, const PackM<B, K>& y) { PackM<B, K> r; GLAM_FORK r.a[i] = and_(x.a[i], y.a[i]); return r; }
GLAM_PK PackM<B, K> or_(const PackM<B, K>& x, const PackM<B, K>& y) { PackM<B, K> r; GLAM_FORK r.a[i] = or_(x.a[i], y.a[i]); return r; }
GLAM_PK PackM<B, K> not_(const PackM<B, K>& x) { PackM<B, K> r; GLAM_FORK r.a[i] = not_(x.a[i]); return r; }
template <class B, int K> struct Tr<Pack<B, K>> {
    using P = Pack<B, K>;
    using M = PackM<B, K>;
    static constexpr int n = Tr<B>::N, N = K * n;
    GLAM_AI P set(double v) { P r; const B b = Tr<B>::set(v); GLAM_FORK r.a[i] = b; return r; }
    GLAM_AI P load(const double* p) { P r; GLAM_FORK r.a[i] = Tr<B>::load(p + n * i); return r; }
    GLAM_AI void store(double* p, const P& v) { GLAM_FORK Tr<B>::store(p + n * i, v.a[i]); }
    GLAM_AI unsigned bits(const M& m) { unsigned r = 0; GLAM_FORK r |= Tr<B>::bits(m.a[i]) << (n * i); return r; }
    GLAM_AI P gather(const double* const* p, int j) { P r; GLAM_FORK r.a[i] = Tr<B>::gather(p + n * i, j); return r; }
    GLAM_AI P gatherf(const float* const* p, int j) { P r; GLAM_FORK r.a[i] = Tr<B>::gatherf(p + n * i, j); return r; }
    GLAM_AI P icbrt0(const P& q) { P r; GLAM_FORK r.a[i] = Tr<B>::icbrt0(q.a[i]); return r; }
    GLAM_AI void split(const P& a, P& m, P& e) { GLAM_FORK Tr<B>::split(a.a[i], m.a[i], e.a[i]); }
};
#undef GLAM_PK2
#undef GLAM_FORK
#undef GLAM_PK

// the widest batch type of this build
#if defined(GLAM_ABL_LANES)  // ablation: batches one problem at a time
using Wide = D1;
using Duo = Pack<D1, 2>;
#elif defined(GLAM_SIMD_AVX512)
using Wide = Pack<D8, 2>;
using Duo = D4;
#elif defined(GLAM_SIMD_AVX2)
using Wide = Pack<D4, 2>;
using Duo = D4;
#elif defined(GLAM_SIMD_NEON)
using Wide = Pack<D2, 4>;
using Duo = D2;  // one register, for the two solutions of one multi-revolution problem
#else
using Wide = D1;
using Duo = Pack<D1, 2>;
#endif

}  // inline namespace
}  // namespace kernel
}  // namespace glam
#endif  // GLAM_KERNEL
