// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// g-lam: a fast Lambert solver (zero and multiple revolutions).
//
// Formulation: Izzo (2015) / Lancaster-Blanchard non-dimensional variables
// (lambda, T, x).  Differences from Izzo's solver:
//   1. Initial guess from a compact (~35 KB, L1-resident) piecewise polynomial
//      table in coordinates chosen so that no acos/log/pow is needed: guess
//      error is ~1e-4 or better over the realistic domain, so a single
//      quartic-order Householder step usually reaches machine precision.
//      Guess evaluation is branch-light and division-free (Estrin scheme).
//   2. Streamlined geometry and velocity reconstruction, including a
//      cancellation-free sqrt(1 - rho^2) for transfer angles near 0 / 2 pi.
//   3. Stopping test on the step size tuned for the quartic convergence rate.
//
// Units: any consistent set; mu is the gravitational parameter.
#pragma once
#include <algorithm>
#include <cmath>
#include "guess_table.hpp"
#include "tof.hpp"
#include "xm_table.hpp"
#include "branch_table.hpp"

// Ablation switches (docs/ablation.md). All are off in normal builds; each one replaces one
// component of g-lam by the conventional alternative, for measuring what that component buys:
//   GLAM_ABL_TOF     time-of-flight evaluation: Izzo's (Lancaster/Lagrange/Battin switching) instead of T = eta K + G
//   GLAM_ABL_GUESS   starting guesses: Izzo's analytic starters instead of the tables (zero- and multi-rev)
//   GLAM_ABL_GEOM    geometry and velocities: textbook lambda = sqrt(1 - c/s), sigma^2 = 1 - lambda^2,
//                    T1 = 2/3 (1 - lambda^3), and the plain velocity formulas (with their cancellations)
//   GLAM_ABL_FAST    no single-step fast path (every solve goes through the general loop)
//   GLAM_ABL_BRACKET no bracket safeguard (plain Householder steps, wherever they land)
//   GLAM_ABL_STOP    stopping test |dx| < tol absolute (no scaling by the distance to the branch ends,
//                    no tightened tolerance in the edge zones)
//   GLAM_ABL_DOMAIN  guess table used as if it had a hard domain edge at T = 100 T1 (coordinate clamped)
//   GLAM_ABL_TMIN    solve_all without the T_min(M) > M pi bound: every M up to Mmax is attempted
#ifdef GLAM_ABL_TOF
#include "../../src/baselines/izzo_lean.hpp"
#endif

namespace glam {

// ---------------------------------------------------------------- guess ----
namespace detail {

inline double poly2(const double* co, double s, double t) {
    static_assert(glam_table::D == 5, "Estrin evaluation written for degree 5");
    const double t2 = t * t, t4 = t2 * t2;
    double r[6];
    for (int i = 0; i < 6; ++i) {
        const double* a = co + 6 * i;
        r[i] = (a[0] + a[1] * t) + t2 * (a[2] + a[3] * t) + t4 * (a[4] + a[5] * t);
    }
    const double s2 = s * s, s4 = s2 * s2;
    return (r[0] + r[1] * s) + s2 * (r[2] + r[3] * s) + s4 * (r[4] + r[5] * s);
}

inline double clamp1(double v) { return std::fmin(1.0, std::fmax(-1.0, v)); }

}  // namespace detail

// lambda in (-1,1); sigma = sqrt(1 - lambda^2); T non-dimensional TOF; T1 parabolic TOF.
inline double guess(double lambda, double sigma, double T, double T1) {
    using namespace glam_table;
    const bool sh = T <= T1;
    const double q = T1 / T;           // > 1 in the short (hyperbolic) region
    const double cs = T / T1;          // short-region coordinate
#ifdef GLAM_ABL_DOMAIN
    const double cr = std::cbrt(std::fmax(q, 0.01));  // ablation: table "ends" at T = 100 T1
#else
    const double cr = std::cbrt(q);    // rest-region coordinate (valid when q < 1)
#endif
    int js = 0, jr = 0;
    for (int e = 0; e < short_ne; ++e) js += cs >= short_ce[e];
    for (int e = 0; e < rest_ne; ++e) jr += cr >= rest_ce[e];
    const int jc = sh ? js : jr;
    const double c = sh ? cs : cr;
    const double cmid = sh ? short_c_mid[jc] : rest_c_mid[jc];
    const double cih = sh ? short_c_ih[jc] : rest_c_ih[jc];

    const bool in = std::fabs(lambda) <= 0.8;
    const double tl = lambda / (1.0 + sigma);   // = tan(asin(lambda)/2), singularity-free coordinate
    const int ii = std::min(NP - 1, std::max(0, (int)((tl + 0.5) * 8.0)));
    int io = 0;
    for (int e = 0; e < outer_ne; ++e) io += sigma >= outer_ce[e];
    const int ip = in ? ii : io;
    const double p = in ? tl : sigma;
    const double pmid = in ? inner_t_mid[ip] : outer_s_mid[ip];
    const double pih = in ? inner_t_ih[ip] : outer_s_ih[ip];
    const int band = in ? 0 : (lambda > 0 ? 1 : 2);
    const int idx = ((band * 2 + (sh ? 0 : 1)) * NP + ip) * NC + jc;

    const double s = detail::clamp1((p - pmid) * pih);
    const double t = detail::clamp1((c - cmid) * cih);
    const double v = detail::poly2(coef[idx], s, t);
    const double hc = v * cr;
    return sh ? 1.0 + v * (q - 1.0) : hc * hc - 1.0;
}

// ------------------------------------------------------------- solver -------
// Geometry and non-dimensional quantities shared by all solution branches.
struct Geom {
    double R1, R2, c, s, dx, dy, dz, h[3], hn, hn2, sgn, sig2, lambda, sigma, T, l2, l3, T1, mu;
    const double *r1, *r2;
};

#if defined(_MSC_VER)
#define GLAM_NOINLINE __declspec(noinline)
#else
#define GLAM_NOINLINE __attribute__((noinline))
#endif

// make_geom's reference-normal branch, kept out of line so that the common path stays small
// enough to inline. Sets g.sgn (before the cw flip) and, for antipodal endpoints, the plane.
GLAM_NOINLINE inline bool geom_ref(const double r1[3], const double* nref, double dot, double rr, Geom& g) {
    if (dot < 0 && g.hn <= 4.0 * 2.220446049250313e-16 * rr) {
        // Antipodal: plane normal = component of nref perpendicular to r1, scaled to |h| ~ R1 R2.
        const double k = (nref[0] * r1[0] + nref[1] * r1[1] + nref[2] * r1[2]) / (g.R1 * g.R1);
        const double n[3] = {nref[0] - k * r1[0], nref[1] - k * r1[1], nref[2] - k * r1[2]};
        const double nn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        const double nr = std::sqrt(nref[0] * nref[0] + nref[1] * nref[1] + nref[2] * nref[2]);
        if (!(nn > 1e-6 * nr)) return false;  // nref (nearly) parallel to r1: plane still undefined
        for (int i = 0; i < 3; ++i) g.h[i] = n[i] * (rr / nn);
        g.hn = rr;  // hn2 keeps the true |r1 x r2|^2 (used in lambda, ~0 here)
        g.sgn = 1.0;
        return true;
    }
    if (!(g.hn > 0)) return false;
    g.sgn = (g.h[0] * nref[0] + g.h[1] * nref[1] + g.h[2] * nref[2] < 0) ? -1.0 : 1.0;
    return true;
}

// Returns false on degenerate input (r1 parallel to r2, or tof <= 0).
//
// nref (optional, nonzero, not parallel to r1) is a reference normal. It replaces +z as the axis
// that defines the direction: prograde is counter-clockwise about nref (h . nref > 0). When r1 and
// r2 are antipodal to within rounding (|r1 x r2| <= 4 eps R1 R2, so the computed r1 x r2 carries no
// information about the plane), the transfer plane is taken from nref instead: its component
// perpendicular to r1. Without nref, behaviour is unchanged (+z reference; exactly collinear
// endpoints are degenerate).
template <bool kRef>
inline bool make_geom_t(const double r1[3], const double r2[3], double tof, double mu, bool cw, Geom& g,
                        const double* nref) {
    g.r1 = r1; g.r2 = r2; g.mu = mu;
    g.R1 = std::sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    g.R2 = std::sqrt(r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2]);
    g.dx = r2[0] - r1[0]; g.dy = r2[1] - r1[1]; g.dz = r2[2] - r1[2];
    g.c = std::sqrt(g.dx * g.dx + g.dy * g.dy + g.dz * g.dz);
    g.s = 0.5 * (g.R1 + g.R2 + g.c);
    g.h[0] = r1[1] * r2[2] - r1[2] * r2[1]; g.h[1] = r1[2] * r2[0] - r1[0] * r2[2]; g.h[2] = r1[0] * r2[1] - r1[1] * r2[0];
    g.hn2 = g.h[0] * g.h[0] + g.h[1] * g.h[1] + g.h[2] * g.h[2];
    g.hn = std::sqrt(g.hn2);
    if (!(tof > 0)) return false;
    const double dot = r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2];
    const double rr = g.R1 * g.R2;
    if constexpr (kRef) {
        if (!geom_ref(r1, nref, dot, rr, g)) return false;
    } else {
        (void)nref;
        if (!(g.hn > 0)) return false;
        g.sgn = (g.h[2] < 0) ? -1.0 : 1.0;  // transfer angle > pi seen from +z => long way
    }
    if (cw) g.sgn = -g.sgn;
    g.sig2 = g.c / g.s;
    // lambda without cancellation (the textbook sqrt(1 - c/s) loses accuracy near theta = pi):
    // lambda^2 = (s - c)/s = (R1 R2 + r1.r2) / (2 s^2), with R1 R2 + r1.r2 = |h|^2 / (R1 R2 - r1.r2)
    // when r1.r2 < 0.  (This is Gooding's q = sqrt(R1 R2) cos(theta/2) / s, written in vectors.)
    const double P = dot >= 0 ? rr + dot : g.hn2 / (rr - dot);
    g.lambda = g.sgn * std::sqrt(0.5 * P) / g.s;
#ifdef GLAM_ABL_GEOM
    g.lambda = g.sgn * std::sqrt(1.0 - g.c / g.s);
    g.sig2 = 1.0 - g.lambda * g.lambda;
#endif
    g.sigma = std::sqrt(g.sig2);
    g.T = tof * std::sqrt(2.0 * mu / g.s) / g.s;
    g.l2 = g.lambda * g.lambda; g.l3 = g.l2 * g.lambda;
    // T1 = 2/3 (1 - lambda^3) without cancellation for lambda -> 1: 1 - l^3 = sig2 (1 + l + l^2) / (1 + l)
#ifdef GLAM_ABL_GEOM
    g.T1 = 2.0 / 3.0 * (1.0 - g.l3);
#else
    g.T1 = 2.0 / 3.0 * (g.lambda > 0 ? g.sig2 * (1.0 + g.lambda + g.l2) / (1.0 + g.lambda) : 1.0 - g.l3);
#endif
    return true;
}

// True when make_geom (with a reference normal) took the plane from it: antipodal endpoints to within
// rounding. g.hn2 keeps the true |r1 x r2|^2 in that case.
inline bool geom_ref_plane(const Geom& g, const double r1[3], const double r2[3]) {
    const double dot = r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2];
    const double rr = g.R1 * g.R2;
    return dot < 0 && std::sqrt(g.hn2) <= 4.0 * 2.220446049250313e-16 * rr;
}

// The reference-normal variant is a separate, out-of-line instantiation: the common path
// (nref == nullptr) is the original geometry code with nothing added, so it inlines as before.
GLAM_NOINLINE inline bool make_geom_ref(const double r1[3], const double r2[3], double tof, double mu, bool cw, Geom& g,
                                        const double* nref) {
    return make_geom_t<true>(r1, r2, tof, mu, cw, g, nref);
}

inline bool make_geom(const double r1[3], const double r2[3], double tof, double mu, bool cw, Geom& g,
                      const double* nref = nullptr) {
    if (nref) return make_geom_ref(r1, r2, tof, mu, cw, g, nref);
    return make_geom_t<false>(r1, r2, tof, mu, cw, g, nullptr);
}

// T(x) and its first three derivatives. Izzo's recursions (2015, Eq. 22) with
// sigma^2 supplied exactly; 0/0 at x = 1 is avoided by evaluating the derivatives
// 1e-6 away from the parabola (affects convergence rate only, see docs).
struct TD { double T, DT, DDT, DDDT, E; bool nearpar; };
inline TD tof_derivs(const Geom& g, const LamCtx& k, double x) {
    TD r;
    double E = (x - 1.0) * (x + 1.0);
    double lx = g.lambda * x;
    double y = std::sqrt(g.sig2 + lx * lx);
    double eta;  // y - lambda x, cancellation-free (from tof_Ey), used in DT below
#ifdef GLAM_ABL_TOF
    const unsigned Nrev = (unsigned)std::lround(k.Mpi / kPi);
    r.T = izzo_lean::x2tof(izzo_lean::Ctx{g.lambda}, x, Nrev);
    eta = (lx > 0) ? g.sig2 / (y + lx) : y - lx;
#else
    r.T = tof_Ey(k, x, E, y, &eta);
#endif
    double xd = x, td = r.T;
    // only x -> +1 (the parabola) is 0/0; near x = -1 the recursions are well defined
    // (multi-rev: x = 1 is a pole of T, not a 0/0, and the recursions are evaluated where they are)
    r.nearpar = k.Mpi == 0.0 && std::fabs(x - 1.0) < 5e-7;
    if (r.nearpar) {
        xd = (x >= 1.0) ? 1.0 + 1e-6 : 1.0 - 1e-6;
        E = (xd - 1.0) * (xd + 1.0); lx = g.lambda * xd; y = std::sqrt(g.sig2 + lx * lx);
#ifdef GLAM_ABL_TOF
        td = izzo_lean::x2tof(izzo_lean::Ctx{g.lambda}, xd, Nrev);
        eta = (lx > 0) ? g.sig2 / (y + lx) : y - lx;
#else
        td = tof_Ey(k, xd, E, y, &eta);
#endif
    }
    r.E = E;
    const double inv = -1.0 / E;
    const double iy = 1.0 / y, iy2 = iy * iy, iy3 = iy2 * iy;
    const double kl = 2.0 * g.sig2 * g.l3;
    // Izzo's 3 T x - 2 + 2 lambda^3 x / y, with 2 - 2 lambda^3 x / y = 2 (y - lambda^3 x) / y written as
    // 2 (eta + sig2 lambda x) / y (eta = y - lambda x, lambda x - lambda^3 x = sig2 lambda x): the plain
    // form loses all digits as lambda -> 1, where y - lambda^3 x ~ sig2 (found by validation/hunt.py)
    r.DT = (3.0 * td * xd - 2.0 * (eta + g.sig2 * lx) * iy) * inv;
    r.DDT = (3.0 * td + 5.0 * xd * r.DT + kl * iy3) * inv;
    r.DDDT = (7.0 * xd * r.DDT + 8.0 * r.DT - 3.0 * kl * g.l2 * xd * iy3 * iy2) * inv;
    return r;
}

// Safeguarded Householder (quartic) iteration for T(x) = T* on a monotone branch.
// The bracket is kept on e = 1 + x in (elo, ehi); 'decreasing' says how T varies with x.
// Returns the number of iterations (>= 1), or -1 if the iterate became non-finite or the
// stopping test was not met within max_iter.
inline int iterate(const Geom& g, const LamCtx& k, double& x, double elo, double ehi, bool decreasing,
                   double step_tol, int max_iter, bool tight = false, bool fast = true) {
    const double tol_edge = 1e-14;
    // Fast path for the common case: one quartic step, accepted if it lands inside the bracket and
    // meets the stopping test (same criteria as the loop below, without its bookkeeping).
#ifdef GLAM_ABL_FAST
    fast = false;
#endif
    if (fast && !tight && g.sig2 >= 1e-4) {
        const TD d = tof_derivs(g, k, x);
        const double delta = d.T - g.T;
        const double DT2 = d.DT * d.DT;
        const double xn = x - delta * (DT2 - delta * d.DDT * 0.5) / (d.DT * (DT2 - delta * d.DDT) + d.DDDT * delta * delta * (1.0 / 6.0));
#ifdef GLAM_ABL_STOP
        const double scale = 1.0;
#else
        const double scale = (xn < 0.0) ? 1.0 + xn : (k.Mpi > 0.0 ? std::min(1.0, 1.0 - xn) : std::max(1.0, xn));
#endif
        const double en = 1.0 + xn;
#ifdef GLAM_ABL_BRACKET
        const bool inb = true;
#else
        const bool inb = en > elo && en < ehi;
#endif
        if (!d.nearpar && std::fabs(xn - 1.0) >= 1e-6 && inb && std::fabs(xn - x) <= step_tol * scale) {
            x = xn;
            return 1;
        }
    }
    int it = 0;
    double last_delta = INFINITY;
    for (; it < max_iter; ++it) {
        const TD d = tof_derivs(g, k, x);
        const double delta = d.T - g.T;
        last_delta = delta;
        const double DT2 = d.DT * d.DT;
        double xn = x - delta * (DT2 - delta * d.DDT * 0.5) / (d.DT * (DT2 - delta * d.DDT) + d.DDDT * delta * delta * (1.0 / 6.0));
        // root is at larger x if (T too big and T decreasing) or (T too small and T increasing)
        if ((delta > 0) == decreasing) elo = std::max(elo, 1.0 + x); else ehi = std::min(ehi, 1.0 + x);
        double en = 1.0 + xn;
        // the bracket is only enforced against real excursions; near the root, rounding noise in
        // delta can put a perfectly good step a few ulps outside it
#ifdef GLAM_ABL_BRACKET
        if (false) {
#else
        // ...but the singular ends of the domain (x = -1; x = +1 for multi-rev) are never crossed
        if (!(en > elo * (1.0 - 1e-9) && en < ehi * (1.0 + 1e-9) && en > 0.0 && (k.Mpi == 0.0 || en < 2.0))) {
#endif
            en = std::isinf(ehi) ? 4.0 * elo + 1.0 : (elo > 0 ? std::sqrt(elo * ehi) : 0.25 * ehi);
            xn = en - 1.0;
        }
        const double step = std::fabs(xn - x);
        x = xn;
        // derivative error ~ eps/|x^2-1| only matters within ~1e-6 of the parabola (see docs)
#ifdef GLAM_ABL_STOP
        const bool edge = tight;
#else
        const bool edge = tight || d.nearpar || std::fabs(x - 1.0) < 1e-6 || g.sig2 < 1e-4;
#endif
        // step measured against the distance to the singular end(s) of the branch: x = -1 always,
        // and x = +1 for multi-rev (T -> infinity there); zero-rev crosses x = 1 smoothly
        // (hyperbolic zero-rev x can be large: relative to x there)
#ifdef GLAM_ABL_STOP
        const double scale = 1.0;
#else
        const double scale = (x < 0.0) ? 1.0 + x : (k.Mpi > 0.0 ? std::min(1.0, 1.0 - x) : std::max(1.0, x));
#endif
        if (!std::isfinite(x)) return -1;
        // floor of 4 ulps of x: near x = +-1 the scaled edge tolerance can be below the spacing of
        // doubles, which would otherwise run the loop to max_iter
        if (step <= std::fmax((edge ? tol_edge : step_tol) * scale, 4.4e-16 * std::fabs(x))) return it + 1;
        // residual already at rounding level (|T(x) - T*| <= 8 ulps of T*): the step just taken is the
        // last useful one. Near the multi-rev minimum T'(x) -> 0, so rounding noise in T makes the
        // steps themselves noisy (~eps T / |T'|) and the step test above can never be met there.
        if (std::fabs(delta) <= 1.78e-15 * g.T) return it + 1;  // 8 ulps (4 ulps already suffice on every test set)
    }
    // max_iter reached: accept an iterate whose residual is still within 1e-13 relative (rounding noise
    // larger than expected, e.g. on another platform); anything else is a genuine failure.
    return std::fabs(last_delta) <= 1e-13 * g.T ? max_iter : -1;
}

// Terminal velocities from the converged x (Izzo 2015 reconstruction, with every
// subtraction rewritten in cancellation-free form).
inline void velocities(const Geom& g, double x, double v1[3], double v2[3]) {
    const double* r1 = g.r1; const double* r2 = g.r2;
    const double gamma = std::sqrt(g.mu * g.s * 0.5);
    const double ic = 1.0 / g.c;
    // R1 - R2 without cancellation: (R1^2 - R2^2)/(R1 + R2), R1^2 - R2^2 = -(r2 - r1).(r1 + r2)
    const double dR = -(g.dx * (r1[0] + r2[0]) + g.dy * (r1[1] + r2[1]) + g.dz * (r1[2] + r2[2])) / (g.R1 + g.R2);
#ifdef GLAM_ABL_GEOM
    const double rho = (g.R1 - g.R2) * ic;
#else
    const double rho = dR * ic;
#endif
    // sqrt(1 - rho^2): c^2 - (R1-R2)^2 = 2 (R1 R2 - r1.r2), and R1 R2 - r1.r2 = |h|^2 / (R1 R2 + r1.r2) when r1.r2 > 0
    const double dot = r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2];
    const double rr = g.R1 * g.R2;
    const double gap = dot > 0 ? g.hn2 / (rr + dot) : rr - dot;
#ifdef GLAM_ABL_GEOM
    const double sigma_r = std::sqrt(1.0 - rho * rho);
    (void)gap;
#else
    const double sigma_r = std::sqrt(2.0 * gap) * ic;
#endif
    const double lambda = g.lambda, l2 = g.l2, sig2 = g.sig2;
    const double lxf = lambda * x;
    const double y = std::sqrt(sig2 + lxf * lxf);
    const double ly = lambda * y;
    // (ly - x), (ly + x), (y + lambda x) without cancellation, using
    // l2 y^2 - x^2 = sig2 (l2 - x^2 (1 + l2))  and  y^2 - l2 x^2 = sig2
    const double nq = sig2 * (l2 - x * x * (1.0 + l2));
    const bool same = (lambda > 0) == (x > 0);
#ifdef GLAM_ABL_GEOM
    const double lymx = ly - x, lypx = ly + x, ypl = y + lxf;
    (void)nq; (void)same;
#else
    const double lymx = same ? nq / (ly + x) : ly - x;
    const double lypx = same ? ly + x : nq / (ly - x);
    const double ypl = (lxf < 0) ? sig2 / (y - lxf) : y + lxf;
#endif
    const double iR1 = 1.0 / g.R1, iR2 = 1.0 / g.R2;
    // vr1 ~ lymx - rho lypx and vr2 ~ -(lymx + rho lypx) cancel when rho -> +-1 (one radius much larger
    // than the other, chord nearly radial). Since lymx + lypx = 2 lambda y and lymx - lypx = -2 x exactly,
    //   lymx - rho lypx = 2 lambda y - (1 + rho) lypx = -2 x + (1 - rho) lypx,
    //   lymx + rho lypx = 2 lambda y - (1 - rho) lypx = -2 x + (1 + rho) lypx,
    // with 1 -+ rho from (1 - rho)(1 + rho) = 2 gap / c^2 without cancellation.
    double q1, q2;
#ifdef GLAM_ABL_GEOM
    q1 = lymx - rho * lypx; q2 = lymx + rho * lypx;
#else
    if (rho < -0.5) {
        const double opr = 2.0 * gap / (g.c * (g.c - dR));  // 1 + rho
        q1 = 2.0 * ly - opr * lypx;
        q2 = -2.0 * x + opr * lypx;
    } else if (rho > 0.5) {
        const double omr = 2.0 * gap / (g.c * (g.c + dR));  // 1 - rho
        q1 = -2.0 * x + omr * lypx;
        q2 = 2.0 * ly - omr * lypx;
    } else {
        q1 = lymx - rho * lypx; q2 = lymx + rho * lypx;
    }
#endif
    const double vr1 = gamma * q1 * iR1;
    const double vr2 = -gamma * q2 * iR2;
    const double vt = gamma * sigma_r * ypl;
    // v = (vr/R) r + (vt/R^2) (n x r), with unit normal n = (sgn/|h|) h
    const double nsc = g.sgn / g.hn;
    const double a1 = vr1 * iR1, b1 = vt * iR1 * iR1 * nsc;
    const double a2 = vr2 * iR2, b2 = vt * iR2 * iR2 * nsc;
    const double* h = g.h;
    const double t1[3] = {h[1] * r1[2] - h[2] * r1[1], h[2] * r1[0] - h[0] * r1[2], h[0] * r1[1] - h[1] * r1[0]};
    const double t2[3] = {h[1] * r2[2] - h[2] * r2[1], h[2] * r2[0] - h[0] * r2[2], h[0] * r2[1] - h[1] * r2[0]};
    for (int j = 0; j < 3; ++j) {
        v1[j] = a1 * r1[j] + b1 * t1[j];
        v2[j] = a2 * r2[j] + b2 * t2[j];
    }
}

// ---------------------------------------------------------------- zero rev --
inline int solve0_x_raw(const Geom& g, double& x, double step_tol, int max_iter);

// Solve for x on precomputed geometry. Returns iterations used (>= 1), or -1 if not converged.
// Within 1e-3 of the parabola (x = 1) Izzo's derivative recursions lose accuracy (they divide by
// (1 - x^2)^n), which degrades the convergence order of the quartic step: the accepted iterate can be
// ~1e-12 off. T itself is accurate there (series form), and DT is accurate enough for one Newton
// correction, which restores full accuracy. Found on 1e6 constructed problems (docs/validation.md).
inline int solve0_x(const Geom& g, double& x, double step_tol = 1e-4, int max_iter = 60) {
    const int it = solve0_x_raw(g, x, step_tol, max_iter);
#ifndef GLAM_ABL_STOP
    if (it > 0 && std::fabs(x - 1.0) < 1e-3) {
        const LamCtx k{g.lambda, g.l2, g.l3, g.sig2};
        const TD d = tof_derivs(g, k, x);
        const double xn = x - (d.T - g.T) / d.DT;
        if (std::isfinite(xn) && xn > -1.0) x = xn;
        return it + 1;
    }
#endif
    return it;
}

inline int solve0_x_raw(const Geom& g, double& x, double step_tol, int max_iter) {
    const double lambda = g.lambda, sig2 = g.sig2, sigma = g.sigma, T = g.T, T1 = g.T1, l2 = g.l2, l3 = g.l3;
#ifdef GLAM_ABL_GUESS
    if (false) {
#else
    if (sigma >= glam_table::outer_s_mid[0] - 1.0 / glam_table::outer_s_ih[0]) {  // sigma >= 0.03 (table edge)
#endif
        x = guess(lambda, sigma, T, T1);
    } else {
        // Below the table (endpoints nearly coincident): Izzo's analytic guess, with
        // T00 = acos(lambda) + lambda sigma evaluated without cancellation.
        const double T00 = (lambda > 0 ? 2.0 * std::asin(std::sqrt(0.5 * sig2 / (1.0 + lambda))) : std::acos(lambda)) + lambda * sigma;
        if (T >= T00) x = -(T - T00) / (T - T00 + 4.0);
        else if (T <= T1) x = T1 * (T1 - T) / (0.4 * (1.0 - l2 * l3) * T) + 1.0;
        else x = std::exp(std::log(T / T00) * 0.69314718055994529 / std::log(T1 / T00)) - 1.0;
    }
    const LamCtx k{lambda, l2, l3, sig2};
    // Zero-rev fast path: one quartic Householder step with the minimal acceptance test (no bracket
    // is needed: x > -1 is the whole domain). Otherwise the safeguarded loop continues.
#ifdef GLAM_ABL_FAST
    if (false) {
#else
    if (sig2 >= 1e-4) {
#endif
        const TD d = tof_derivs(g, k, x);
        const double delta = d.T - T;
        const double DT2 = d.DT * d.DT;
        const double xn = x - delta * (DT2 - delta * d.DDT * 0.5) / (d.DT * (DT2 - delta * d.DDT) + d.DDDT * delta * delta * (1.0 / 6.0));
#ifdef GLAM_ABL_STOP
        const double scale = 1.0;
#else
        const double scale = (xn < 0.0) ? 1.0 + xn : std::max(1.0, xn);
#endif
#ifdef GLAM_ABL_BRACKET
        const bool inb = true;
#else
        const bool inb = xn > -1.0;
#endif
        if (!d.nearpar && std::fabs(xn - 1.0) >= 1e-6 && inb && std::fabs(xn - x) <= step_tol * scale) { x = xn; return 1; }
    }
    return iterate(g, k, x, 0.0, INFINITY, true, step_tol, max_iter, false, /*fast=*/false);
}

// Prograde (counter-clockwise about +z) unless cw. Returns iterations used (>= 1), 0 on bad input,
// -1 if the iteration did not converge (v1, v2 are then not written).
inline int solve0(const double r1[3], const double r2[3], double tof, double mu, bool cw,
                  double v1[3], double v2[3], double step_tol = 1e-4, int max_iter = 60,
                  const double* nref = nullptr) {
    Geom g;
    if (!make_geom(r1, r2, tof, mu, cw, g, nref)) return 0;
    double x;
    const int it = solve0_x(g, x, step_tol, max_iter);
    if (it < 0) return -1;
    velocities(g, x, v1, v2);
    return it;
}

// ---------------------------------------------------------------- multi rev -
// Guess for x_M, the minimum of T(x) for M >= 1 revolutions (table in (lambda, 1/M)).
inline double xm_guess(double lambda, double sigma, int M) {
    using namespace glam_xm;
    const double mu_ = 1.0 / M;
    const int jc = (mu_ >= 0.05) + (mu_ >= 0.2) + (mu_ >= 0.5);
    const bool in = std::fabs(lambda) <= 0.8;
    const int ii = std::min(3, std::max(0, (int)((lambda + 0.8) * 2.5)));
    const int io = (sigma >= 0.08) + (sigma >= 0.2);
    const int ip = in ? ii : io;
    const double p = in ? lambda : sigma;
    const double pmid = in ? glam_table::inner_p_mid[ip] : glam_table::outer_p_mid[ip];
    const double pih = in ? glam_table::inner_p_ih[ip] : glam_table::outer_p_ih[ip];
    const int band = in ? 0 : (lambda > 0 ? 1 : 2);
    const double sl = detail::clamp1((p - pmid) * pih);
    const double tl = detail::clamp1((mu_ - mu_mid[jc]) * mu_ih[jc]);
    const double gval = detail::poly2(coef[(band * NP + ip) * NC + jc], sl, tl);
    return gval / (1.5 * M * kPi);
}

// Normalised branch-root guess A (see gen_branch_table.py) from the float32 3-D table.
inline double branch_A(const float (*coef)[60], double lambda, double sigma, int M, double v) {
    using namespace glam_branch;
    static_assert(DL == 3 && DM == 2 && DV == 4, "evaluation written for degrees (3,2,4)");
    const bool in = std::fabs(lambda) <= 0.8;
    const int ii = std::min(3, std::max(0, (int)((lambda + 0.8) * 2.5)));
    const int io = (sigma >= p_outer[1]) + (sigma >= p_outer[2]);
    const int ip = in ? ii : io;
    const double* pe = in ? p_inner : p_outer;
    const double p = in ? lambda : sigma;
    const int band = in ? 0 : (lambda > 0 ? 1 : 2);
    const double mu_ = 1.0 / M;
    const int jm = (mu_ >= mu_e[1]) + (mu_ >= mu_e[2]);
    const int kv = (v >= v_e[1]) + (v >= v_e[2]);
    const double s = detail::clamp1((2.0 * p - (pe[ip] + pe[ip + 1])) / (pe[ip + 1] - pe[ip]));
    const double t = detail::clamp1((2.0 * mu_ - (mu_e[jm] + mu_e[jm + 1])) / (mu_e[jm + 1] - mu_e[jm]));
    const double w = detail::clamp1((2.0 * v - (v_e[kv] + v_e[kv + 1])) / (v_e[kv + 1] - v_e[kv]));
    const float* c = coef[((band * NPC + ip) * NM + jm) * NV + kv];
    const double w2 = w * w;
    double rows[12];
    for (int q = 0; q < 12; ++q) {
        const float* a = c + 5 * q;
        rows[q] = (a[0] + a[1] * w) + w2 * (a[2] + a[3] * w + a[4] * w2);
    }
    const double t2 = t * t;
    double si[4];
    for (int i = 0; i < 4; ++i) si[i] = rows[3 * i] + rows[3 * i + 1] * t + rows[3 * i + 2] * t2;
    const double s2 = s * s;
    return (si[0] + si[1] * s) + s2 * (si[2] + si[3] * s);
}

struct MrevStats { int it_min, it_long, it_short; };

// M >= 1 revolutions. Returns 2 if both solutions exist (left root x < x_M -> v1L,v2L,
// the short-period solution; right root x > x_M -> v1S,v2S, the long-period solution), 0 if T* is below the minimum time for M revolutions,
// -1 on bad input.
// x-solver on precomputed geometry: returns 2 (xl = left root x < x_M = short-period, xr = right root = long-period),
// 0 (no solution: T* < T_min(M)) or -2 (an iteration did not converge).
inline int solveM_x(const Geom& g, int M, double& xl, double& xr, MrevStats* st = nullptr,
                    double step_tol = 1e-4, int max_iter = 60) {
    // T_min(M) > M pi (docs/tmin_bound.md): below that bound there is certainly no solution
    if (g.T <= M * kPi) {
        if (st) *st = MrevStats{0, 0, 0};
        return 0;
    }
    LamCtx k{g.lambda, g.l2, g.l3, g.sig2};
    k.Mpi = M * kPi;
    // 1. x_M: table guess + Halley on dT/dx = 0 (cubic convergence), safeguarded to (-1, 1)
#ifdef GLAM_ABL_GUESS
    const bool table = false;
#else
    const bool table = g.sigma >= 0.03;
#endif
    // below the table, start from the table's edge value (clamped sigma) rather than x = 0
#ifdef GLAM_ABL_GUESS
    double xm = 0.0;  // Izzo: Halley from x = 0 (the minimum-energy point)
#else
    double xm = xm_guess(g.lambda, std::max(g.sigma, 0.03), M);
#endif
    double Tmin = 0, DDTm = 0;
    int itm = 0;
    // From the table guess (relative error <= 4e-4) one cubic step leaves ~1e-10; that is enough,
    // because x_M only separates the branches and T_min is used with a second-order correction.
    // Outside the table, iterate with a bracket: dT/dx < 0 left of x_M and > 0 right of it.
    const int itm_max = table ? 1 : 60;
    double blo = -1.0, bhi = 1.0;
    for (; itm < itm_max; ++itm) {
        const TD d = tof_derivs(g, k, xm);
        if (d.DT < 0) blo = std::max(blo, xm); else bhi = std::min(bhi, xm);
        const double step = -2.0 * d.DT * d.DDT / (2.0 * d.DDT * d.DDT - d.DT * d.DDDT);
        double xn = xm + step;
        if (!(xn > blo && xn < bhi)) xn = 0.5 * (blo + bhi);
        // second-order estimate of the minimum value at the new point
        const double dd = xn - xm;
        Tmin = d.T + dd * (d.DT + 0.5 * dd * d.DDT);
        DDTm = d.DDT + dd * d.DDDT;
        xm = xn;
        if (std::fabs(dd) < 1e-13 * (1.0 + std::fabs(xm))) { ++itm; break; }
    }
    // Close to the minimum time the two roots nearly merge (a near-double root): T' is small, the
    // quartic rate degrades, and x_M must be known more precisely to separate the branches. In that
    // zone refine x_M fully and iterate the branches to a tight tolerance.
    const bool nearmin = (g.T - Tmin) < 2.5e-3 * Tmin;
    if (nearmin && table) {
        for (int extra = 0; extra < 8; ++extra, ++itm) {
            const TD d = tof_derivs(g, k, xm);
            const double step = -2.0 * d.DT * d.DDT / (2.0 * d.DDT * d.DDT - d.DT * d.DDDT);
            const double xn = xm + step;
            Tmin = d.T + step * (d.DT + 0.5 * step * d.DDT);
            DDTm = d.DDT + step * d.DDDT;
            xm = xn;
            if (std::fabs(step) < 1e-15 * (1.0 + std::fabs(xm))) break;
        }
    }
    if (st) st->it_min = itm;
    if (g.T < Tmin) return 0;
    // 2. branch guesses: 3-D tables in (lambda, 1/M, v) inside their domain, analytic otherwise
    const double q = Tmin / g.T;
    const double v = std::sqrt(std::max(0.0, 1.0 - q));
    if (table && v <= glam_branch::v_e[3]) {
        const double u = std::cbrt(q * q);
        xl = branch_A(glam_branch::coefL, g.lambda, g.sigma, M, v) * (1.0 + xm) * u - 1.0;
        xr = 1.0 - branch_A(glam_branch::coefR, g.lambda, g.sigma, M, v) * (1.0 - xm) * u;
    } else {
        const double dq = std::sqrt(2.0 * (g.T - Tmin) / DDTm);
#ifdef GLAM_ABL_GUESS
        if (false) {
#else
        if (dq < 0.3) { xl = xm - dq; xr = xm + dq; }
        else {
#endif
            double tmp = std::pow((M * kPi + kPi) / (8.0 * g.T), 2.0 / 3.0);
            xl = (tmp - 1.0) / (tmp + 1.0);
            tmp = std::pow((8.0 * g.T) / (M * kPi), 2.0 / 3.0);
            xr = (tmp - 1.0) / (tmp + 1.0);
        }
    }
    xl = std::min(xl, xm - 1e-12); xr = std::max(xr, xm + 1e-12);
    const int il = iterate(g, k, xl, 0.0, 1.0 + xm, true, step_tol, max_iter, nearmin);
    const int ir = iterate(g, k, xr, 1.0 + xm, 2.0, false, step_tol, max_iter, nearmin);
    if (st) { st->it_long = il; st->it_short = ir; }
    return (il < 0 || ir < 0) ? -2 : 2;
}

// M >= 1 revolutions. Returns 2 if both solutions exist (left root x < x_M -> v1L,v2L,
// the short-period solution; right root x > x_M -> v1S,v2S, the long-period solution), 0 if T* is below the minimum time for M revolutions,
// -1 on bad input, -2 if an iteration did not converge.
inline int solveM(const double r1[3], const double r2[3], double tof, double mu, bool cw, int M,
                  double v1L[3], double v2L[3], double v1S[3], double v2S[3],
                  MrevStats* st = nullptr, double step_tol = 1e-4, int max_iter = 60,
                  const double* nref = nullptr) {
    Geom g;
    if (M < 1 || !make_geom(r1, r2, tof, mu, cw, g, nref)) return -1;
    double xl, xr;
    const int k = solveM_x(g, M, xl, xr, st, step_tol, max_iter);
    if (k != 2) return k;
    velocities(g, xl, v1L, v2L);
    velocities(g, xr, v1S, v2S);
    return 2;
}

// ---------------------------------------------------------- all solutions --
// One Lambert solution: M complete revolutions; branch 0 for M = 0, -1 = short-period
// (x < x_M, smaller semi-major axis), +1 = long-period (x > x_M). x is the converged Lancaster variable.
struct Solution { double v1[3], v2[3], x; int M, branch; };

// Every solution with 0..Mmax revolutions, in order M = 0, (1,short), (1,long), (2,short), ...
// Geometry is computed once. Since T_min(M) >= M*pi and T_min increases with M, the search stops
// at the first M without a solution. Returns the number written (<= cap), -1 on bad input, or -2 if
// any iteration did not converge.
inline int solve_all(const double r1[3], const double r2[3], double tof, double mu, bool cw, int Mmax,
                     Solution* out, int cap, const double* nref = nullptr) {
    Geom g;
    if (!make_geom(r1, r2, tof, mu, cw, g, nref) || cap < 1) return -1;
    int n = 0;
    double x;
    if (solve0_x(g, x) < 0) return -2;
    velocities(g, x, out[0].v1, out[0].v2);
    out[0].x = x; out[0].M = 0; out[0].branch = 0;
    n = 1;
#ifdef GLAM_ABL_TMIN
    const int Mcap = Mmax;  // no bound: try every M, and do not stop at the first infeasible one
    for (int M = 1; M <= Mcap && n + 2 <= cap; ++M) {
        double xl, xr;
        if (solveM_x(g, M, xl, xr) != 2) continue;
#else
    const int Mcap = (int)std::min<double>(Mmax, std::floor(g.T / kPi));
    for (int M = 1; M <= Mcap && n + 2 <= cap; ++M) {
        double xl, xr;
        const int k = solveM_x(g, M, xl, xr);
        if (k == -2) return -2;
        if (k != 2) break;
#endif
        Solution& a = out[n++]; velocities(g, xl, a.v1, a.v2); a.x = xl; a.M = M; a.branch = -1;
        Solution& b = out[n++]; velocities(g, xr, b.v1, b.v2); b.x = xr; b.M = M; b.branch = +1;
    }
    return n;
}

}  // namespace glam
