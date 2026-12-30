// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The g-lam 2 kernel: one straight-line Lambert solve, written once as a template and compiled for
// one lane (single calls) and for vectors of 2 to 16 lanes (batches). No libm calls, no per-lane
// branches; every quantity is computed in a form without subtractive cancellation.
//
//   geometry   r1 x r2 by compensated products, lambda, sigma^2 = c/s, 1 +- lambda, T
//   zero_x     zero revolutions: table guess, quartic Householder steps on T(x) = T
//   multi_min  M >= 1: the minimum of T(x) (Halley on T' = 0), which decides existence
//   multi_x    M >= 1: the requested branch
//   velocity   v1, v2 from x
//
// Time of flight: T = eta K + (psi - sin-like term) / |1 - x^2|^(3/2), with
//   eta K = (1 + lambda) sigma^2 / (y + x)       x > 0      (eta = y - lambda x)
//         = (1 + lambda) (y - x) / (1 - x^2)     x <= 0
//   z = sin^2(psi/2) = (1 - x^2) eta^2 / (2 (1 + |cos psi|))   (or 1 - that when cos psi < 0)
//   G = 2 g^(3/2) R(z)                           |z| < 0.3, smooth through the parabola z = 0
//     = (2 asin(sqrt z) - w) / (1 - x^2)^(3/2)   ellipse
//     = (w - log(w + cosh psi)) / (x^2 - 1)^(3/2) hyperbola
// R(z) = (asin(sqrt z) - sqrt(z (1 - z))) / z^(3/2) and asin(sqrt z)/sqrt z are minimax-like
// polynomials (tools/tablegen/gen_kernel_poly.py).
//
// Each step is accepted by a scale-aware bound on the quartic remainder. Lanes that do not meet it, and
// degenerate or extreme inputs, are reported as unsolved and go to the safeguarded solver in glam.hpp.
//
// Credits: variables and derivative recursions after Izzo (2015) and Lancaster & Blanchard (1969);
// a b - c d by two fused multiply-adds is Kahan's method; its use for r1 x r2 follows Fastlambert (see tof.hpp).
#pragma once
#include <cstddef>
#include <cstdint>
#include <cstring>

#include "branch_table.hpp"
#include "guess.hpp"
#include "simd.hpp"
#include "xm_table.hpp"

namespace glam {
namespace kernel {
// status: 0 solved, 1 no solution (T below the minimum for rev revolutions), -1 left to the safeguarded solver
struct Job {
    const double *r1, *r2, *tof;
    double mu;
    const double* normal;  // null: +z
    bool cw;
    int rev, branch;
    double *v1, *v2;
    int* status;
};
}  // namespace kernel
}  // namespace glam

#ifdef GLAM_KERNEL
namespace glam {
namespace kernel {
inline namespace GLAM_KERNEL_NS {

// kR deg 19 rel err 6.49e-17
inline constexpr double kR[20] = {0.6666666666666666, 0.2, 0.10714285714285844, 0.06944444444444565, 0.049715909090435995, 0.037860576922634566, 0.03007812506703129, 0.02464384197443963, 0.02067163889654542, 0.017663860362918962, 0.01532168062444791, 0.01345523257595015, 0.01193434924719715, 0.010683737971790945, 0.009717102460542562, 0.008825925991863996, 0.007310073109945363, 0.006700257863278216, 0.010108591050112331, 0.009389100825762163};
// kA deg 17 rel err 1.54e-16
// kA deg 19 rel err 8.08e-18
inline constexpr double kA[20] = {1.0, 0.16666666666666963, 0.07499999999921603, 0.044642857225197834, 0.030381939881673394, 0.022372313172485805, 0.017349310327158196, 0.01401917204006966, 0.01092934906491237, 0.015091795028583365, -0.026316324552338826, 0.1809574620911065, -0.6641236302549411, 2.0016041109291547, -4.535791802822955, 7.768165374555008, -9.669659398550623, 8.32498352944691, -4.438816692066939, 1.1264192878807509};
// kL deg 7 rel err 2.35e-18
inline constexpr double kL[8] = {1.0, 0.3333333333333384, 0.19999999999639223, 0.1428571438302127, 0.11111098240604712, 0.09091831448492649, 0.07655847223094848, 0.0740920253687267};
constexpr double kPiD = 3.14159265358979323846;

// Coefficients are read from memory. Left to themselves, compilers rebuild each one from immediates
// (five instructions apiece on ARM), which costs more than the arithmetic it feeds.
GLAM_AI const double* opaque(const double* p) {
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+r"(p));
#endif
    return p;
}
enum : int { c13, c29, c1481, c35243, c16, cR, cPi, cNear, cNear2, cAcc, cCol, cColRef, cN };
alignas(64) constexpr double kC[cN] = {1.0 / 3, 2.0 / 9, 14.0 / 81, 35.0 / 243, 1.0 / 6, 0.3, kPiD, 0.02, 1e-4, 1e-16,
                                       4.440892098500626e-16, 8.881784197001252e-16};

template <class V> GLAM_AI V S(double a) { return Tr<V>::set(a); }
template <class V> GLAM_AI bool any(const typename Tr<V>::M& m) { return Tr<V>::bits(m) != 0; }
template <class V> GLAM_AI bool all(const typename Tr<V>::M& m) { return Tr<V>::bits(m) == (unsigned)((1ull << Tr<V>::N) - 1); }

// a b - c d to ~1 ulp
template <class V> GLAM_AI V diff_prod(const V& a, const V& b, const V& c, const V& d) {
#ifdef GLAM_ABL_CROSS
    return a * b - c * d;
#else
    const V w = c * d;
    return fma_(a, b, -w) + fnma_(c, d, w);
#endif
}

template <class V> GLAM_AI V poly20(const double* c, const V& z) {  // Estrin
    c = opaque(c);
    const V z2 = z * z, z4 = z2 * z2, z8 = z4 * z4, z16 = z8 * z8;
    V p[10], q[5];
    for (int i = 0; i < 10; ++i) p[i] = fma_(S<V>(c[2 * i + 1]), z, S<V>(c[2 * i]));
    for (int i = 0; i < 5; ++i) q[i] = fma_(p[2 * i + 1], z2, p[2 * i]);
    const V r0 = fma_(q[1], z4, q[0]), r1 = fma_(q[3], z4, q[2]);
    return fma_(q[4], z16, fma_(r1, z8, r0));
}

template <class V> GLAM_AI V log_(const V& a) {  // a > 0, normal
    V m, e;
    Tr<V>::split(a, m, e);
    const V one = S<V>(1.0), s = (m - one) / (m + one), z = s * s, z2 = z * z, z4 = z2 * z2, s2 = s + s;
    const double* c = opaque(kL);
    const V hi = fma_(fma_(S<V>(c[7]), z, S<V>(c[6])), z2, fma_(S<V>(c[5]), z, S<V>(c[4])));
    const V lo = fma_(fma_(S<V>(c[3]), z, S<V>(c[2])), z2, S<V>(c[1]) * z);
    return fma_(e, S<V>(6.93147180369123816490e-01), fma_(s2, fma_(hi, z4, lo), fma_(e, S<V>(1.90821492927058770002e-10), s2)));
}

template <class V> GLAM_AI V icbrt_(const V& q) {  // q^(-1/3), q > 0, relative error ~1e-9
    const double* k = opaque(kC);
    const V r = Tr<V>::icbrt0(q), e = fnma_(q * r, r * r, S<V>(1.0)), e2 = e * e;
    return fma_(r * e, fma_(e2, fma_(e, S<V>(k[c35243]), S<V>(k[c1481])), fma_(e, S<V>(k[c29]), S<V>(k[c13]))), r);
}

// degree-5 x degree-5 table polynomial (coefficients gathered per lane); collapsed in s first, because
// t is the coordinate that becomes known last
template <class V> GLAM_AI V table2(const double* const* cp, const V& s, const V& t) {
    const V t2 = t * t, t4 = t2 * t2, s2 = s * s, s4 = s2 * s2;
    V r[6];
    for (int k = 0; k < 6; ++k)
        r[k] = fma_(s4, fma_(Tr<V>::gather(cp, k + 30), s, Tr<V>::gather(cp, k + 24)),
                    fma_(s2, fma_(Tr<V>::gather(cp, k + 18), s, Tr<V>::gather(cp, k + 12)),
                         fma_(Tr<V>::gather(cp, k + 6), s, Tr<V>::gather(cp, k))));
    return fma_(t4, fma_(r[5], t, r[4]), fma_(t2, fma_(r[3], t, r[2]), fma_(r[1], t, r[0])));
}
template <class V> GLAM_AI V clamp1_(const V& a) { return min_(S<V>(1.0), max_(S<V>(-1.0), a)); }

// ------------------------------------------------------------------ geometry
template <class V> struct Geo {
    V q1, q2, R1, R2, c, ic, s, dx, dy, dz, h0, h1, h2, hn, gap, sgn;
    V lam, alam, l2, l3, sig, sig2, opl, T, sms;
};

// n: reference normal, or null for +z. Returns the lanes with a usable plane and tof > 0.
template <class V>
GLAM_STEP typename Tr<V>::M geometry(const V r1[3], const V r2[3], const V& tof, const V& mu2, const V& cwsgn, const V* n, Geo<V>& g) {
    const V O = S<V>(1.0), Z = S<V>(0.0), H = S<V>(0.5);
    g.q1 = fma_(r1[0], r1[0], fma_(r1[1], r1[1], r1[2] * r1[2])); g.R1 = sqrt_(g.q1);
    g.q2 = fma_(r2[0], r2[0], fma_(r2[1], r2[1], r2[2] * r2[2])); g.R2 = sqrt_(g.q2);
    g.dx = r2[0] - r1[0]; g.dy = r2[1] - r1[1]; g.dz = r2[2] - r1[2];
    g.c = sqrt_(fma_(g.dx, g.dx, fma_(g.dy, g.dy, g.dz * g.dz)));
    g.s = H * (g.R1 + g.R2 + g.c);
    g.h0 = diff_prod(r1[1], r2[2], r1[2], r2[1]);
    g.h1 = diff_prod(r1[2], r2[0], r1[0], r2[2]);
    g.h2 = diff_prod(r1[0], r2[1], r1[1], r2[0]);
    const V hn2 = fma_(g.h0, g.h0, fma_(g.h1, g.h1, g.h2 * g.h2));
    g.hn = sqrt_(hn2);
    const V dot = fma_(r1[0], r2[0], fma_(r1[1], r2[1], r1[2] * r2[2])), rr = g.R1 * g.R2;
    // R1 R2 + r1.r2 and R1 R2 - r1.r2: their product is |h|^2, so neither needs a subtraction
    const V big = rr + abs_(dot), tiny = hn2 / big;
    const typename Tr<V>::M obt = lt(dot, Z);
    const V P = sel(obt, tiny, big);
    g.gap = sel(obt, big, tiny);
    const V hz = n ? fma_(g.h0, n[0], fma_(g.h1, n[1], g.h2 * n[2])) : g.h2;
    g.sgn = sel(lt(hz, Z), -cwsgn, cwsgn);
    const V is = O / g.s;
    g.ic = O / g.c;
    g.sig2 = g.c * is;
    g.sig = sqrt_(g.sig2);
    g.alam = sqrt_(H * P) * is;
    g.lam = copysign_(g.alam, g.sgn);
    g.l2 = g.lam * g.lam; g.l3 = g.l2 * g.lam;
    g.sms = sqrt_(mu2 * g.s);
    g.T = tof * g.sms * (O / (g.s * g.s));
    const typename Tr<V>::M lpos = lt(Z, g.lam);
    const V op = O + g.alam, om = g.sig2 / op;  // 1 + |lambda|, 1 - |lambda|
    g.opl = sel(lpos, op, om);
    const double* k = opaque(kC);
    // kCollinear of glam.hpp; with a reference normal kAntipodalRef, below which the plane comes from it
    return and_(lt(S<V>(k[n ? cColRef : cCol]) * rr, g.hn), lt(Z, tof));
}

// ------------------------------------------------------------------ zero revolutions
// Starting guess from a table indexed by the exponent bits of T: inside [2^e, 2^(e+1)) the coordinate is T
// itself, so neither a cube root nor a division stands between T and the guess. The other coordinate is
// u = lambda / (1 + sigma), uniform over all transfer angles; its cell comes from sigma^2, known earlier.
template <class V> GLAM_AI V zero_guess(const Geo<V>& g) {
    using namespace glam_table;
    constexpr int N = Tr<V>::N;
    const V O = S<V>(1.0), u = g.lam / (O + g.sig);
    double aS[N], aT[N], aG[N];
    const float* cp[N];
    Tr<V>::store(aS, g.sig2); Tr<V>::store(aT, g.T); Tr<V>::store(aG, g.sgn);
#ifdef GLAM_ABL_GUESS
    bool out = true;
#else
    bool out = false;
#endif
    for (int i = 0; i < N; ++i) {
        std::int64_t w, h;
        std::memcpy(&w, &aT[i], 8); std::memcpy(&h, &aG[i], 8);
        std::int64_t e = (w >> 52) - 1023 - E0;
        const bool o = (std::uint64_t)e > (std::uint64_t)(E1 - E0);
        out |= o;
        e = o ? 0 : e;
        const int q = aS[i] < 1.0 ? (int)(aS[i] * 32.0) : 31;  // NaN: 31
        const unsigned m = cell_index[(h < 0 ? 32 : 0) + q][e];
        cp[i] = cell[(m >> 2) + (((unsigned)(w >> 49) & 7u) >> (3 - (m & 3)))];
    }
    const V s = (u - Tr<V>::gatherf(cp, 0)) * Tr<V>::gatherf(cp, 1), t = (g.T - Tr<V>::gatherf(cp, 2)) * Tr<V>::gatherf(cp, 3);
    const V t2 = t * t, t4 = t2 * t2, s2 = s * s, s4 = s2 * s2;
    V r[6];
    for (int k = 0; k < 6; ++k)
        r[k] = fma_(s4, fma_(Tr<V>::gatherf(cp, k + 34), s, Tr<V>::gatherf(cp, k + 28)),
                    fma_(s2, fma_(Tr<V>::gatherf(cp, k + 22), s, Tr<V>::gatherf(cp, k + 16)),
                         fma_(Tr<V>::gatherf(cp, k + 10), s, Tr<V>::gatherf(cp, k + 4))));
    V x = fma_(t4, fma_(r[5], t, r[4]), fma_(t2, fma_(r[3], t, r[2]), fma_(r[1], t, r[0]))) - O;
    if (out) {  // T outside the table: analytic, lane by lane
        double xx[N], aL[N], sg[N];
        Tr<V>::store(xx, x); Tr<V>::store(aL, g.lam); Tr<V>::store(sg, g.sig);
        for (int i = 0; i < N; ++i)
            if (!in_table(aT[i])) xx[i] = guess_outside(aL[i], sg[i], aS[i], aT[i]);
        x = Tr<V>::load(xx);
    }
    return x;
}

// The same root from the inverse Taylor series in f, for small f. The derivatives are those at the target
// T, d1 = t1 + c1 f, d2 = t2 + c2 f, d3 = t3 + c3 f, so every coefficient is ready before T(x) is, and no
// division follows it. The c's carry the 1 / (1 - x^2) of the recursions, whose powers are kept to f^4:
//   dx = (f/d1) (1 + f d2/(2 d1^2) + f^2 (3 d2^2 - d1 d3)/(6 d1^4)),  expanded in f.
template <class V>
GLAM_AI V inverse_step(const V& f, const V& t1, const V& t2, const V& t3, const V& c1, const V& c2, const V& c3) {
    const V O = S<V>(1.0), H = S<V>(0.5), i = O / t1, i2 = i * i, i46 = i2 * i2 * S<V>(opaque(kC)[c16]);
    const V p = c1 * i, h = H * t2 * i2, m = H * c2 * i2;
    const V s0 = fma_(S<V>(3.0) * t2, t2, -(t1 * t3)) * i46;
    const V s1 = fma_(S<V>(6.0) * t2, c2, -fma_(c1, t3, t1 * c3)) * i46;
    const V s2 = fma_(S<V>(3.0) * c2, c2, -(c1 * c3)) * i46;
    const V b2 = h - p;
    const V b3 = fma_(p, fnma_(S<V>(3.0), h, p), m + s0);
    const V b4 = fnma_(p, fma_(p, fnma_(S<V>(6.0), h, p), fma_(S<V>(3.0), m, S<V>(5.0) * s0)), s1);
    const V b5 = fma_(p, fma_(p, fma_(p, fnma_(S<V>(10.0), h, p), fma_(S<V>(6.0), m, S<V>(15.0) * s0)), S<V>(-5.0) * s1), s2);
    const V f2 = f * f;
    return (f * i) * fma_(f2, fma_(f2, b5, fma_(b4, f, b3)), fma_(b2, f, O));
}

// What the velocities need, at the last abscissa x where T was evaluated; the root is x + d. These
// terms (a square root and two divisions) are thus computed while T(x) is, not after it.
template <class V> struct Root { V x, d, y, y1, y2, y3, y4, ypl, lypx, lymx; };  // y(x + d) = y + y1 d + y2 d^2 + ...

// lx = lambda x, y = sqrt(sigma^2 + lx^2), a = y + |lx|, b = sigma^2 / a
template <class V> GLAM_AI Root<V> root_at(const Geo<V>& g, const V& x, const V& lx, const V& y, const V& iy, const V& a, const V& b) {
    const V Z = S<V>(0.0), ly = g.lam * y;
    const typename Tr<V>::M same = lt(Z, lx);
    // lambda y +- x without cancellation: their product is sigma^2 (lambda^2 - x^2 (1 + lambda^2))
    const V big = sel(same, ly + x, ly - x), sm = g.sig2 * fnma_(x * x, S<V>(1.0) + g.l2, g.l2) / big;
    const V y1 = g.lam * lx * iy, p = y1 * iy, y2 = S<V>(0.5) * (g.l2 * g.sig2) * (iy * iy * iy);
    return {x, Z, y, y1, y2, -(y2 * p), y2 * fma_(p, p, S<V>(-0.5) * y2 * iy), sel(same, a, b), sel(same, big, sm), sel(same, sm, big)};
}
template <class V> GLAM_AI Root<V> root_at(const Geo<V>& g, const V& x) {
    const V lx = g.lam * x, y = sqrt_(fma_(lx, lx, g.sig2)), a = y + abs_(lx);
    return root_at(g, x, lx, y, S<V>(1.0) / y, a, g.sig2 / a);
}
template <class V> GLAM_AI Root<V> pick(const typename Tr<V>::M& m, const Root<V>& a, const Root<V>& b) {
    return {sel(m, a.x, b.x), sel(m, a.d, b.d), sel(m, a.y, b.y), sel(m, a.y1, b.y1), sel(m, a.y2, b.y2),
            sel(m, a.y3, b.y3), sel(m, a.y4, b.y4), sel(m, a.ypl, b.ypl),
            sel(m, a.lypx, b.lypx), sel(m, a.lymx, b.lymx)};
}

// quartic Householder step for f = T(x) - T
template <class V> GLAM_AI V householder(const V& f, const V& d1, const V& d2, const V& d3) {
    const V dd = d1 * d1, fd = f * d2;
    return f * fnma_(S<V>(0.5), fd, dd) / fma_(d3 * f, f * S<V>(opaque(kC)[c16]), d1 * (dd - fd));
}

template <class V> GLAM_STEP typename Tr<V>::M zero_x(const Geo<V>& g, Root<V>& root) {
    using M = typename Tr<V>::M;
    constexpr int N = Tr<V>::N;
    const V O = S<V>(1.0), Z = S<V>(0.0), TW = S<V>(2.0);
    const V T = g.T, lam = g.lam, l2 = g.l2, sig2 = g.sig2, is2 = O / sig2;
    const V kl = TW * sig2 * g.l3;
    const double* k = opaque(kC);
    V x = zero_guess(g);
    M ok = lt(O, Z);
    for (int it = 0; it < 8; ++it) {
        const V E = (x - O) * (x + O), aE = abs_(E), lx = lam * x, y = sqrt_(fma_(lx, lx, sig2)), iy = O / y;
        const V a = y + abs_(lx), b = sig2 / a, eta = sel(lt(Z, lx), b, a);
        const M xp = lt(Z, x);
        const V inv = sel(xp, sig2, y - x) / sel(xp, y + x, -E), eK = g.opl * inv;
        const V cps = fma_(x, eta, lam);  // cos psi or cosh psi
        // gg = eta^2 / (2 (1 + |cos psi|)) with eta = n1 / m1, cos psi = cn / m1: one division
        const V m1 = sel(lt(Z, lx), a, O), n0 = sel(lt(Z, lx), sig2, a), cn = fma_(x, n0, lam * m1);
        const V den = TW * m1 * (m1 + abs_(cn)), idn = O / den, eta2 = eta * eta;
        const V gg = n0 * n0 * idn, z = -E * gg, sg = n0 * sqrt_(den) * idn;
        const M cpos = le(Z, cn), rA = and_(cpos, lt(abs_(z), S<V>(k[cR]))), hyp = lt(Z, E);
        const V iE = O / E;
        V Ga = Z, G;
        if constexpr (N == 1) {
            if (rA) {
                Ga = TW * gg * sg * poly20<V>(kR, z);
                G = Ga;
            } else {
                const V sE = sqrt_(aE), w = sE * eta;
                V num;
                if (hyp) num = w - log_<V>(w + cps);
                else { const V p = TW * sE * sg * poly20<V>(kA, z); num = sel(cpos, p, S<V>(k[cPi]) - p) - w; }
                G = num * (iE * iE * sE);
            }
        } else {
            Ga = TW * gg * sg * poly20<V>(kR, z);
            const V sE = sqrt_(aE), w = sE * eta, p = TW * sE * sg * poly20<V>(kA, max_(z, Z));
            V num = sel(cpos, p, S<V>(k[cPi]) - p) - w;
            const M rH = and_(hyp, not_(rA));
            if (any<V>(rH)) num = sel(rH, w - log_<V>(sel(rH, w + cps, O)), num);
            G = sel(rA, Ga, num * (iE * iE * sE));
        }
        const V Tx = eK + G, de = Tx - T;
        // Izzo's recursions, started from the target T (known before the polynomials finish) and
        // corrected linearly, hence exactly, for de: shortens the dependency chain
        const V iy2 = iy * iy, iy3 = iy2 * iy, nE = -iE, x3 = S<V>(3.0) * x, k5 = x3 * (kl * l2) * (iy3 * iy2);
        const V x5 = S<V>(5.0) * x, x7 = S<V>(7.0) * x, k3 = kl * iy3;
        const V t1 = fma_(x3, T, -(TW * fma_(sig2, lx, eta) * iy)) * nE;
        const V t2 = fma_(x5, t1, fma_(S<V>(3.0), T, k3)) * nE;
        const V t3 = fma_(x7, t2, fma_(S<V>(8.0), t1, -k5)) * nE;
        const V c1 = x3 * nE, c2 = nE * fma_(x5, c1, S<V>(3.0)), c3 = nE * fma_(x7, c2, S<V>(8.0) * c1);
        V dx = inverse_step(de, t1, t2, t3, c1, c2, c3);
        // around the parabola the recursions divide by a small 1 - x^2: T' directly from the formula
        const M nr = and_(xp, lt(aE, S<V>(k[cNear]))), nr2 = and_(xp, lt(aE, S<V>(k[cNear2])));
        const M big = or_(nr, not_(lt(abs_(dx), S<V>(5e-4) * min_(min_(y, O + x), aE))));
        if (any<V>(big)) {  // near-parabolic, or not close to the root yet
            V d1 = fma_(c1, de, t1), d2 = fma_(c2, de, t2), d3 = fma_(c3, de, t3);
            const V Rp = fma_(fma_(fma_(S<V>(6 * kR[6]), z, S<V>(5 * kR[5])), z, S<V>(4 * kR[4])), z * z * z,
                              fma_(fma_(S<V>(3 * kR[3]), z, S<V>(2 * kR[2])), z, S<V>(kR[1])));
            const V n1 = -(eK * fma_(l2 * x, iy, O) * inv * is2) - iy * fma_(S<V>(3.0) * Ga, lam + gg, gg * sg * Rp * eta2);
            const V n2 = sel(nr2, fnma_(S<V>(8.0), n1, k5) * S<V>(1.0 / 7) * (TW - x), fma_(x5, n1, fma_(S<V>(3.0), Tx, k3)) * nE);
            d1 = sel(nr, n1, d1); d2 = sel(nr, n2, d2);
            d3 = sel(nr, sel(nr2, Z, fma_(x7, n2, fma_(S<V>(8.0), n1, -k5)) * nE), d3);
            dx = sel(big, householder(de, d1, d2, d3), dx);
        }
        const V xn = x - dx;
        // remainder of a quartic step ~ dx^4 / (distance to the nearest singularity)^3
        const V sc = sel(lt(xn, Z), O + xn, max_(O, xn)), ym = min_(O, y), dx2 = dx * dx, sc2 = sc * sc;
        const M dom = lt(-O, xn);
        const M acc = and_(and_(le(dx2 * dx2, S<V>(k[cAcc]) * ym * ym * ym * sc2 * sc2), dom), or_(not_(nr2), lt(abs_(dx), S<V>(1e-5))));
        Root<V> now = root_at(g, x, lx, y, iy, a, b);
        now.d = -dx;
        root = it ? pick<V>(ok, root, now) : now;
        ok = or_(ok, acc);
        x = sel(dom, xn, S<V>(0.5) * (x - O));
        if (all<V>(ok)) break;
    }
    return ok;
}

// ------------------------------------------------------------------ M >= 1 revolutions
template <class V> struct TDer { V T, d1, d2, d3, lx, y, iy, a, b; };

// T(x) on the M-revolution curve (-1 < x < 1) and its derivatives from Izzo's recursions
template <class V> GLAM_AI TDer<V> multi_t(const Geo<V>& g, const V& Mpi, const V& x) {
    const V O = S<V>(1.0), Z = S<V>(0.0), TW = S<V>(2.0);
    const V E = (O - x) * (O + x), lx = g.lam * x, y = sqrt_(fma_(lx, lx, g.sig2)), iy = O / y, iE = O / E;
    const V a = y + abs_(lx), b = g.sig2 / a, eta = sel(lt(Z, lx), b, a);
    const typename Tr<V>::M xp = lt(Z, x);
    const V eK = g.opl * sel(xp, g.sig2, y - x) / sel(xp, y + x, E);
    const V cps = fma_(x, eta, g.lam), m2 = TW * (O + abs_(cps)), i2m = O / m2, z = E * eta * eta * i2m, sE = sqrt_(E);
    const V p = TW * sE * eta * sqrt_(m2) * i2m * poly20<V>(kA, z);
    const V num = Mpi + fnma_(sE, eta, sel(le(Z, cps), p, S<V>(opaque(kC)[cPi]) - p));
    TDer<V> r;
    r.lx = lx; r.y = y; r.iy = iy; r.a = a; r.b = b;
    r.T = fma_(num, iE * iE * sE, eK);
    const V kl = TW * g.sig2 * g.l3, iy3 = iy * iy * iy;
    r.d1 = fma_(S<V>(3.0) * x, r.T, -(TW * fma_(g.sig2, lx, eta) * iy)) * iE;
    r.d2 = fma_(S<V>(5.0) * x, r.d1, fma_(S<V>(3.0), r.T, kl * iy3)) * iE;
    r.d3 = fma_(S<V>(7.0) * x, r.d2, fma_(S<V>(8.0), r.d1, -(S<V>(3.0) * x * (kl * g.l2) * (iy3 * (iy * iy))))) * iE;
    return r;
}

template <class V> struct Min { V x, T, d2, d3; };

template <class V> GLAM_AI V xm_start(const Geo<V>& g, int rev) {
    using namespace glam_xm;
    constexpr int N = Tr<V>::N;
    const double mu = 1.0 / rev;
    const int jc = (mu >= 0.05) + (mu >= 0.2) + (mu >= 0.5);
    double aL[N], aS[N], pm[N], ph[N];
    const double* cp[N];
    Tr<V>::store(aL, g.lam); Tr<V>::store(aS, g.sig);
    for (int i = 0; i < N; ++i) {
        const bool in = std::fabs(aL[i]) <= 0.8;
        int ii = in ? (int)((aL[i] + 0.8) * 2.5) : 0;  // unused, and possibly NaN, outside
        ii = ii < 0 ? 0 : ii > 3 ? 3 : ii;
        const int io = (aS[i] >= 0.08) + (aS[i] >= 0.2), ip = in ? ii : io, band = in ? 0 : (aL[i] > 0 ? 1 : 2);
        cp[i] = coef[(band * NP + ip) * NC + jc];
        pm[i] = in ? inner_p_mid[ip] : outer_p_mid[ip];
        ph[i] = in ? inner_p_ih[ip] : outer_p_ih[ip];
    }
    const V p = sel(le(g.alam, S<V>(0.8)), g.lam, max_(g.sig, S<V>(0.03)));
    double t = (mu - mu_mid[jc]) * mu_ih[jc];
    t = t < -1.0 ? -1.0 : t > 1.0 ? 1.0 : t;
    return table2<V>(cp, clamp1_((p - Tr<V>::load(pm)) * Tr<V>::load(ph)), S<V>(t)) * S<V>(1.0 / (1.5 * rev * kPiD));
}

// Minimum of T(x) on the curve of rev revolutions. ok: converged (elsewhere the result is unusable).
template <class V> GLAM_STEP typename Tr<V>::M multi_min(const Geo<V>& g, int rev, const V& Mpi, Min<V>& m) {
    using M = typename Tr<V>::M;
    const V O = S<V>(1.0), TW = S<V>(2.0), H = S<V>(0.5);
    const M table = le(S<V>(0.03), g.sig);
    V x = xm_start(g, rev);
    M ok = lt(O, S<V>(0.0));
    for (int it = 0; it < 12; ++it) {
        const TDer<V> d = multi_t(g, Mpi, x);
        const V dx = -TW * d.d1 * d.d2 / fnma_(d.d1, d.d3, TW * d.d2 * d.d2), xn = x + dx, adx = abs_(dx);
        const V Tn = fma_(dx, fma_(dx, fma_(dx, d.d3 * S<V>(1.0 / 6), H * d.d2), d.d1), d.T);
        m.x = sel(ok, m.x, xn); m.T = sel(ok, m.T, Tn);
        m.d2 = sel(ok, m.d2, fma_(dx, d.d3, d.d2)); m.d3 = sel(ok, m.d3, d.d3);
        // one step from the table (cubic convergence, remainder ~1e-10) is enough away from the minimum;
        // a problem close to it needs x_M and T_min to full accuracy
        const M away = and_(table, lt(S<V>(2.5e-3) * Tn, abs_(g.T - Tn)));
        const V rho = min_(min_(O - abs_(xn), d.y), O);
        const M acc = and_(lt(abs_(xn), O), or_(and_(away, lt(adx, S<V>(0.01) * rho)), lt(adx, S<V>(1e-6) * rho)));
        ok = or_(ok, acc);
        x = sel(lt(abs_(xn), O), xn, H * x);
        if (all<V>(ok)) break;
    }
    return ok;
}

// normalised distance of the root from the end of the branch, from the float table (branch_table.hpp)
template <class V> GLAM_AI V branch_start(int branch, const Geo<V>& g, int rev, const V& v) {
    using namespace glam_branch;
    constexpr int N = Tr<V>::N;
    const double mu = 1.0 / rev;
    const int jm = (mu >= mu_e[1]) + (mu >= mu_e[2]);
    double aL[N], aS[N], aV[N], sm[N], sh[N], wm[N], wh[N];
    const float* cp[N];
    Tr<V>::store(aL, g.lam); Tr<V>::store(aS, g.sig); Tr<V>::store(aV, v);
    for (int i = 0; i < N; ++i) {
        const bool in = std::fabs(aL[i]) <= 0.8;
        int ii = in ? (int)((aL[i] + 0.8) * 2.5) : 0;  // unused, and possibly NaN, outside
        ii = ii < 0 ? 0 : ii > 3 ? 3 : ii;
        const int io = (aS[i] >= p_outer[1]) + (aS[i] >= p_outer[2]), ip = in ? ii : io, band = in ? 0 : (aL[i] > 0 ? 1 : 2);
        const int kv = (aV[i] >= v_e[1]) + (aV[i] >= v_e[2]);
        const double* pe = in ? p_inner : p_outer;
        cp[i] = ((branch ? branch < 0 : !(i & 1)) ? coefL : coefR)[((band * NPC + ip) * NM + jm) * NV + kv];
        sm[i] = 0.5 * (pe[ip] + pe[ip + 1]); sh[i] = 2.0 / (pe[ip + 1] - pe[ip]);
        wm[i] = 0.5 * (v_e[kv] + v_e[kv + 1]); wh[i] = 2.0 / (v_e[kv + 1] - v_e[kv]);
    }
    double tt = (2.0 * mu - (mu_e[jm] + mu_e[jm + 1])) / (mu_e[jm + 1] - mu_e[jm]);
    tt = tt < -1.0 ? -1.0 : tt > 1.0 ? 1.0 : tt;
    const V t = S<V>(tt), p = sel(le(g.alam, S<V>(0.8)), g.lam, g.sig);
    const V s = clamp1_((p - Tr<V>::load(sm)) * Tr<V>::load(sh)), w = clamp1_((v - Tr<V>::load(wm)) * Tr<V>::load(wh));
    const V w2 = w * w;
    V si[4];
    for (int i = 0; i < 4; ++i) {
        V row[3];
        for (int k = 0; k < 3; ++k) {
            const int o = 5 * (3 * i + k);
            const V hi = fma_(Tr<V>::gatherf(cp, o + 4), w2, fma_(Tr<V>::gatherf(cp, o + 3), w, Tr<V>::gatherf(cp, o + 2)));
            row[k] = fma_(hi, w2, fma_(Tr<V>::gatherf(cp, o + 1), w, Tr<V>::gatherf(cp, o)));
        }
        si[i] = fma_(fma_(row[2], t, row[1]), t, row[0]);
    }
    const V s2 = s * s;
    return fma_(fma_(si[3], s, si[2]), s2, fma_(si[1], s, si[0]));
}

// Root on one branch: branch < 0 short-period (x < x_M), > 0 long-period (x > x_M); 0: both, short-period in
// the even lanes and long-period in the odd ones. Needs T >= m.T.
template <class V>
GLAM_STEP typename Tr<V>::M multi_x(const Geo<V>& g, int rev, const V& Mpi, const Min<V>& m, int branch, Root<V>& root) {
    using M = typename Tr<V>::M;
    const V O = S<V>(1.0), Z = S<V>(0.0);
    double sd[Tr<V>::N];
    if (!branch) for (int i = 0; i < Tr<V>::N; ++i) sd[i] = i & 1 ? 1.0 : -1.0;
    const V side = branch ? S<V>(branch < 0 ? -1.0 : 1.0) : Tr<V>::load(sd);
    const auto by_side = [&](const V& l, const V& r) GLAM_LAMBDA_AI { return !branch ? sel(lt(side, Z), l, r) : branch < 0 ? l : r; };
    const V q = m.T / g.T, v = sqrt_(max_(Z, O - q)), u = q * icbrt_(q);  // q^(2/3)
    // table guess
    const V A = branch_start<V>(branch, g, rev, v);
    const V tab = side * fnma_(A * fma_(side, -m.x, O), u, O);  // 1 -+ x_M is the length of the branch
    // near the minimum: inverse series of T = T_min + T'' d^2/2 + T''' d^3/6
    const V d2 = S<V>(2.0) * max_(Z, g.T - m.T) / m.d2, d = sqrt_(d2);
    const V ser = m.x + fma_(side, d, -m.d3 / (S<V>(6.0) * m.d2) * d2);
    const M useT = and_(le(S<V>(0.03), g.sig), le(v, S<V>(glam_branch::v_e[3])));
    V x = sel(lt(v, S<V>(0.03)), ser, tab);
    const M out = not_(or_(useT, lt(v, S<V>(0.03))));
    if (any<V>(out)) {  // outside the table: Izzo's starters
        const V a = by_side(S<V>((rev + 1.0) * kPiD / 8.0) / g.T, g.T * S<V>(8.0 / (rev * kPiD))), t = a * icbrt_(a);
        x = sel(out, sel(lt(d, S<V>(0.3) * min_(O, g.sig * S<V>(10.0))), ser, (t - O) / (t + O)), x);
    }
    M ok = lt(O, Z);
    for (int it = 0; it < 8; ++it) {
        const TDer<V> t = multi_t(g, Mpi, x);
        const V de = t.T - g.T, dx = householder(de, t.d1, t.d2, t.d3), xn = x - dx;
        const V end = min_(O - xn, O + xn), dm = (xn - m.x) * side, rho = min_(end, min_(dm, t.y)), dx2 = dx * dx;
        const M dom = and_(lt(Z, end), lt(Z, dm));
        // converged: quartic remainder below rounding, or residual at rounding level (T' ~ 0 near the minimum)
        const M acc = and_(dom, or_(le(dx2 * dx2, S<V>(1e-16) * rho * rho * rho * end), le(abs_(de), S<V>(4.5e-16) * g.T)));
        Root<V> now = root_at(g, x, t.lx, t.y, t.iy, t.a, t.b);
        now.d = -dx;
        root = it ? pick<V>(ok, root, now) : now;
        ok = or_(ok, acc);
        x = sel(dom, xn, S<V>(0.5) * (x + sel(lt(Z, dm), side, m.x)));
        if (all<V>(ok)) break;
    }
    return ok;
}

// The same value in every lane
template <class V> GLAM_AI Geo<V> spread(const Geo<D1>& g) {
    const auto b = [](const D1& a) GLAM_LAMBDA_AI { return S<V>(a.v); };
    return {b(g.q1), b(g.q2), b(g.R1), b(g.R2), b(g.c), b(g.ic), b(g.s), b(g.dx), b(g.dy), b(g.dz), b(g.h0), b(g.h1), b(g.h2),
            b(g.hn), b(g.gap), b(g.sgn), b(g.lam), b(g.alam), b(g.l2), b(g.l3), b(g.sig), b(g.sig2), b(g.opl), b(g.T), b(g.sms)};
}

// ------------------------------------------------------------------ velocities
template <class V> GLAM_AI void frame(const V& a, const V& b, const Geo<V>& g, const V r[3], V o[3]) {
    o[0] = fma_(a, r[0], b * diff_prod(g.h1, r[2], g.h2, r[1]));
    o[1] = fma_(a, r[1], b * diff_prod(g.h2, r[0], g.h0, r[2]));
    o[2] = fma_(a, r[2], b * diff_prod(g.h0, r[1], g.h1, r[0]));
}

template <class V> GLAM_AI void velocity(const Geo<V>& g, const V r1[3], const V r2[3], const Root<V>& root, V v1[3], V v2[3]) {
    using M = typename Tr<V>::M;
    const V O = S<V>(1.0), Z = S<V>(0.0), H = S<V>(0.5), TW = S<V>(2.0);
    // independent of x (computed while the iteration runs)
    const V dR = -fma_(g.dx, r1[0] + r2[0], fma_(g.dy, r1[1] + r2[1], g.dz * (r1[2] + r2[2]))) / (g.R1 + g.R2);
    const V gap2 = TW * g.gap, rho = dR * g.ic, k0 = gap2 * g.ic / (g.c + abs_(dR));
    const V gam = H * g.sms;
    const M away = lt(H, abs_(rho)), neg = lt(rho, Z);
    const V vt = gam * (sqrt_(gap2) * g.ic) * (g.sgn / g.hn), i1 = O / g.q1, i2 = O / g.q2;
    // from x to x + d by the series of y; the remainder is of order d^5
    const V d = root.d, x = root.x + d, d2 = d * d;
    const V dq = fma_(d2, fma_(root.y4, d, root.y3), fma_(root.y2, d, root.y1));  // (y(x + d) - y) / d
    const V ly = g.lam * fma_(dq, d, root.y), ld = g.lam * dq;
    const V ypl = fma_(d, g.lam + dq, root.ypl), lypx = fma_(d, ld + O, root.lypx), lymx = fma_(d, ld - O, root.lymx);
    // lymx -+ rho lypx, rewritten where rho -> +-1 (radii of very different size)
    const V k = k0 * lypx, A = fma_(TW, ly, -k), B = fnma_(TW, x, k);
    const V q1 = sel(away, sel(neg, A, B), fnma_(rho, lypx, lymx)), q2 = sel(away, sel(neg, B, A), fma_(rho, lypx, lymx));
    frame(gam * i1 * q1, vt * i1 * ypl, g, r1, v1);
    frame(-gam * i2 * q2, vt * i2 * ypl, g, r2, v2);
}

template <class V> GLAM_STEP void finish(const Geo<V>& g, const V r1[3], const V r2[3], Root<V>& x, V v1[3], V v2[3]) {
    // nearly coincident endpoints: y may be small, so no series
    const typename Tr<V>::M tiny = lt(g.sig, S<V>(0.03));
    if (any<V>(tiny)) x = pick<V>(tiny, root_at(g, x.x + x.d), x);
    velocity(g, r1, r2, x, v1, v2);
}

// Both solutions of one problem with M revolutions, in two lanes: x[i], v1[i], v2[i] with i = 0 short-period,
// 1 long-period. Same bits as the single solutions. False if either root was not accepted.
inline bool solve_pair(const Geo<D1>& g1, const D1 a1[3], const D1 a2[3], int rev, const D1& Mpi, const Min<D1>& m1, double* x,
                       double* const v1[2], double* const v2[2]) {
    using V = Duo;
    constexpr int N = Tr<V>::N;
    const Geo<V> g = spread<V>(g1);
    const Min<V> m = {S<V>(m1.x.v), S<V>(m1.T.v), S<V>(m1.d2.v), S<V>(m1.d3.v)};
    V r1[3], r2[3], w1[3], w2[3];
    for (int k = 0; k < 3; ++k) { r1[k] = S<V>(a1[k].v); r2[k] = S<V>(a2[k].v); }
    Root<V> r;
    if (!all<V>(multi_x(g, rev, S<V>(Mpi.v), m, 0, r))) return false;
    finish(g, r1, r2, r, w1, w2);
    double o[N];
    Tr<V>::store(o, r.x + r.d); x[0] = o[0]; x[1] = o[1];
    for (int k = 0; k < 3; ++k) {
        Tr<V>::store(o, w1[k]); v1[0][k] = o[0]; v1[1][k] = o[1];
        Tr<V>::store(o, w2[k]); v2[0][k] = o[0]; v2[1][k] = o[1];
    }
    return true;
}

// ------------------------------------------------------------------ drivers
template <class V> GLAM_STEP void solve_lanes(const Job& j, const std::size_t* idx) {
    using M = typename Tr<V>::M;
    constexpr int N = Tr<V>::N;
    const double *p1[N], *p2[N], *pt[N];
    for (int i = 0; i < N; ++i) { p1[i] = j.r1 + 3 * idx[i]; p2[i] = j.r2 + 3 * idx[i]; pt[i] = j.tof + idx[i]; }
    V r1[3], r2[3], n[3], v1[3], v2[3];
    Root<V> x;
    for (int k = 0; k < 3; ++k) { r1[k] = Tr<V>::gather(p1, k); r2[k] = Tr<V>::gather(p2, k); }
    const V tof = Tr<V>::gather(pt, 0), lo = S<V>(0x1p-90), hi = S<V>(0x1p+90);
    if (j.normal) for (int k = 0; k < 3; ++k) n[k] = S<V>(j.normal[k]);
    Geo<V> g;
    M ok = geometry<V>(r1, r2, tof, S<V>(2.0 * j.mu), S<V>(j.cw ? -1.0 : 1.0), j.normal ? n : nullptr, g);
    // magnitudes that need no scaling; false for NaN and infinities
    ok = and_(ok, and_(and_(lt(lo, g.R1), lt(g.R1, hi)), and_(lt(lo, g.R2), lt(g.R2, hi))));
    // beyond this, products of the derivatives (powers of T up to 5) can underflow or overflow
    ok = and_(ok, and_(lt(S<V>(0x1p-100), g.T), lt(g.T, S<V>(0x1p+100))));
    unsigned none = 0;
    if (j.rev == 0) {
        ok = and_(ok, zero_x(g, x));
    } else {
        const V Mpi = S<V>(j.rev * kPiD);
        Min<V> m;
        const M above = lt(Mpi, g.T), mok = multi_min(g, j.rev, Mpi, m);
        // within 1e-6 of the minimum (kNearMin of glam.hpp) the problem needs more than double precision
        const M exists = lt(m.T * S<V>(1.0 + 1e-6), g.T), below = lt(g.T, m.T * S<V>(1.0 - 1e-12));
        none = Tr<V>::bits(and_(ok, or_(not_(above), and_(mok, below))));
        ok = and_(and_(ok, and_(above, mok)), exists);
        if (!any<V>(ok)) x = root_at(g, m.x);
        else ok = and_(ok, multi_x(g, j.rev, Mpi, m, j.branch, x));
    }
    finish(g, r1, r2, x, v1, v2);
    const V sum = abs_(v1[0]) + abs_(v1[1]) + abs_(v1[2]) + abs_(v2[0]) + abs_(v2[1]) + abs_(v2[2]);
    ok = and_(ok, lt(sum, S<V>(0x1p+1000)));
    const unsigned good = Tr<V>::bits(ok);
    double o[6][N];
    for (int k = 0; k < 3; ++k) { Tr<V>::store(o[k], v1[k]); Tr<V>::store(o[3 + k], v2[k]); }
    for (int i = 0; i < N; ++i) {
        const std::size_t q = idx[i];
        if (good >> i & 1) {
            for (int k = 0; k < 3; ++k) { j.v1[3 * q + k] = o[k][i]; j.v2[3 * q + k] = o[3 + k][i]; }
            j.status[q] = 0;
        } else {
            j.status[q] = (none >> i & 1) ? 1 : -1;
        }
    }
}

// Problems [lo, hi). A short last group is filled up with copies of the last problem, so that every
// problem goes through the same vector code whatever the batch size or the number of threads.
template <class V> static void solve_range_as(const Job& j, std::size_t lo, std::size_t hi) {
    constexpr std::size_t N = (std::size_t)Tr<V>::N;
    std::size_t idx[N];
    for (std::size_t i = lo; i < hi; i += N) {
        for (std::size_t k = 0; k < N; ++k) idx[k] = i + k < hi ? i + k : hi - 1;
        solve_lanes<V>(j, idx);
    }
}

}  // inline namespace
}  // namespace kernel
}  // namespace glam
#endif  // GLAM_KERNEL
