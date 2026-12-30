// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// g-lam sensitivities: exact first- and second-order partial derivatives of the terminal
// velocities z = (v1, v2) with respect to the inputs y = (r1, r2, tof), for any solution
// (M revolutions, either branch).
//
// Method:
//  1. Solve normally (double) for the converged Lancaster variable x.
//  2. Inner problem: x depends on the inputs only through (lambda, T). The partials of
//     F(x, lambda, T*) = T(x; lambda) - T* in (x, lambda), up to second order, come from evaluating
//     g-lam's own time-of-flight formula on 2-variable jets. The implicit-function theorem then
//     gives x_lambda, x_T, x_ll, x_lT, x_TT exactly (no iteration, no finite differences).
//  3. Outer problem: lambda(y), T(y) and the velocity reconstruction V(x, y) are evaluated on
//     7-variable jets using the same cancellation-free formulas as the solver; x(y) is composed
//     from step 2 by the chain rule.
// The derivatives are exact derivatives of the formulas, so their accuracy is that of the
// formulas themselves (no truncation error).
#pragma once
#include "glam.hpp"
#include "jet.hpp"

namespace glam {

using J7 = J2<7>;

namespace detail {

// sigma^2 = 1 - lambda^2 as a 2-jet in (x, lambda): value supplied accurately from the geometry,
// derivatives from the identity.
inline J2<2> sig2_jet(double sig2, double lambda) {
    J2<2> s(sig2);
    s.g[1] = -2.0 * lambda;
    s.H[1][1] = -2.0;
    return s;
}

// E = (x - 1)(x + 1) for the derivatives. On a very long flight |x| is within 1e-6 or less of 1, where a double x holds E, and
// with it dx/dT, to only 1e-16 / |E| (four digits left at T = 1e19; validation/attack_derivatives.py). T(E) fixes E to full
// precision there: Newton's method with x = +-sqrt(1 + E). Not at the zero-revolution parabola (x -> 1), where T is smooth.
inline double long_flight_E(double x, double lambda, double sig2, double Mpi, double T) {
    double E = (x - 1.0) * (x + 1.0);
    if (!(E > -0.01 && E < 0.0) || (Mpi == 0.0 && x > 0.0)) return E;
    LamCtx k{lambda, lambda * lambda, lambda * lambda * lambda, sig2};
    k.Mpi = Mpi;
    for (int i = 0; i < 3; ++i) {
        const double lx = lambda * x, y = std::sqrt(sig2 + lx * lx);
        const double t = tof_Ey(k, x, E, y);
        // dT/dE = T'(x) / (2 x), T' = (3 T x - 2 + 2 lambda^3 x / y) / -E
        const double dE = (t - T) * -E * 2.0 * x / (3.0 * t * x - 2.0 + 2.0 * k.l3 * x / y);
        if (!(std::fabs(dE) < 0.5 * std::fabs(E))) break;
        E -= dE;
        if (std::fabs(dE) <= 1e-9 * std::fabs(E)) break;  // quadratic: the next step would be below rounding
    }
    return E;
}

// x(lambda, T) partials by the implicit-function theorem.
struct XPartials { double xl, xT, xll = 0, xlT = 0, xTT = 0; };
// First order only: F_x and F_lambda from 1st-order jets.
inline XPartials x_partials1(double x, double lambda, double sig2, double Mpi, double Tstar) {
    const J1<2> X = J1<2>::var(x, 0), L = J1<2>::var(lambda, 1);
    J1<2> S2(sig2); S2.g[1] = -2.0 * lambda;
    LamCtxT<J1<2>> k{L, L * L, L * L * L, S2};
    k.Mpi = Mpi;
    J1<2> E = (X - 1.0) * (X + 1.0);
    E.v = long_flight_E(x, lambda, sig2, Mpi, Tstar);
    const J1<2> lx = L * X;
    const J1<2> y = sqrt(k.sig2 + lx * lx);
    const J1<2> T = tof_Ey(k, X, E, y);
    XPartials p;
    p.xl = -T.g[1] / T.g[0];
    p.xT = 1.0 / T.g[0];
    return p;
}
inline XPartials x_partials(double x, double lambda, double sig2, double Mpi, double Tstar) {
    const J2<2> X = J2<2>::var(x, 0), L = J2<2>::var(lambda, 1);
    LamCtxT<J2<2>> k{L, L * L, L * L * L, sig2_jet(sig2, lambda)};
    k.Mpi = Mpi;
    J2<2> E = (X - 1.0) * (X + 1.0);
    E.v = long_flight_E(x, lambda, sig2, Mpi, Tstar);
    const J2<2> lx = L * X;
    const J2<2> y = sqrt(k.sig2 + lx * lx);
    const J2<2> T = tof_Ey(k, X, E, y);
    const double Fx = T.g[0], Fl = T.g[1], Fxx = T.H[0][0], Fxl = T.H[0][1], Fll = T.H[1][1];
    XPartials p;
    p.xl = -Fl / Fx;
    p.xT = 1.0 / Fx;
    p.xll = -(Fll + 2.0 * Fxl * p.xl + Fxx * p.xl * p.xl) / Fx;
    p.xlT = -(Fxl * p.xT + Fxx * p.xl * p.xT) / Fx;
    p.xTT = -(Fxx * p.xT * p.xT) / Fx;
    return p;
}

template <class S> inline S dot3(const S a[3], const S b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

}  // namespace detail

// Shared implementation: JT = J2<7> (first and second order) or J1<7> (first order only).
template <class JT, bool kSecond>
inline int solve_sens_impl(const double r1[3], const double r2[3], double tof, double mu, bool cw, int M, int branch,
                           double v1[3], double v2[3], double dz[6][7], double* d2z, const double* nref = nullptr) {
    using J7_ = JT;
    Geom g;
    // With antipodal endpoints the plane comes from nref, not from r1 x r2, and the derivatives
    // with respect to r1, r2 do not exist there: reported as degenerate.
    if (!make_geom(r1, r2, tof, mu, cw, g, nref) || (nref && geom_ref_plane(g, r1, r2))) return -1;
    double x;
    if (M == 0) {
        if (root0(g, x) < 0) return -2;
    } else {
        double xl = 0, xr = 0;
        const int k = rootsM(g, M, branch < 0 ? -1 : 1, xl, xr);
        if (k != 2) return k;
        x = branch < 0 ? xl : xr;
    }
        // --- 7-jet geometry (same formulas as make_geom) --------------------------------------
    J7_ R1v[3], R2v[3];
    for (int i = 0; i < 3; ++i) { R1v[i] = J7_::var(r1[i], i); R2v[i] = J7_::var(r2[i], 3 + i); }
    const J7_ TOF = J7_::var(tof, 6);
    const J7_ R1 = sqrt(detail::dot3(R1v, R1v)), R2 = sqrt(detail::dot3(R2v, R2v));
    J7_ d[3];
    for (int i = 0; i < 3; ++i) d[i] = R2v[i] - R1v[i];
    const J7_ c = sqrt(detail::dot3(d, d));
    const J7_ s = 0.5 * (R1 + R2 + c);
    J7_ h[3] = {R1v[1] * R2v[2] - R1v[2] * R2v[1], R1v[2] * R2v[0] - R1v[0] * R2v[2], R1v[0] * R2v[1] - R1v[1] * R2v[0]};
    for (int i = 0; i < 3; ++i) h[i].v = g.h[i];  // the products nearly cancel here: exact value from make_geom
    const J7_ hn2 = detail::dot3(h, h);
    const J7_ hn = sqrt(hn2);
    const J7_ dot = detail::dot3(R1v, R2v);
    const J7_ rr = R1 * R2;
    const J7_ P = val(dot) >= 0 ? rr + dot : hn2 / (rr - dot);
    const J7_ lambda = g.sgn * sqrt(0.5 * P) / s;
    const J7_ sig2 = c / s;
    const J7_ T = TOF * sqrt(2.0 * mu / s) / s;
    // --- x(y) by the chain rule ----------------------------------------------------------------
    const detail::XPartials xp = detail::x_partials(x, g.lambda, g.sig2, M * kPi, g.T);
    J7_ X(x);
    for (int i = 0; i < 7; ++i) X.g[i] = xp.xl * lambda.g[i] + xp.xT * T.g[i];
    if constexpr (kSecond)
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 7; ++j)
            X.H[i][j] = xp.xll * lambda.g[i] * lambda.g[j] + xp.xlT * (lambda.g[i] * T.g[j] + T.g[i] * lambda.g[j]) +
                        xp.xTT * T.g[i] * T.g[j] + xp.xl * lambda.H[i][j] + xp.xT * T.H[i][j];
    // --- velocities (same formulas as velocities()) --------------------------------------------
    const J7_ gamma = sqrt(mu * s * 0.5);
    const J7_ ic = 1.0 / c;
    J7_ sum[3];
    for (int i = 0; i < 3; ++i) sum[i] = R1v[i] + R2v[i];
    const J7_ dR = -detail::dot3(d, sum) / (R1 + R2);
    const J7_ rho = dR * ic;
    const J7_ gap = val(dot) > 0 ? hn2 / (rr + dot) : rr - dot;
    const J7_ sigma_r = sqrt(2.0 * gap) * ic;
    const J7_ l2 = lambda * lambda;
    const J7_ lxf = lambda * X;
    const J7_ y = sqrt(sig2 + lxf * lxf);
    const J7_ ly = lambda * y;
    const J7_ nq = sig2 * (l2 - X * X * (1.0 + l2));
    const bool same = (val(lambda) > 0) == (x > 0);
    const J7_ lymx = same ? nq / (ly + X) : ly - X;
    const J7_ lypx = same ? ly + X : nq / (ly - X);
    const J7_ ypl = (val(lxf) < 0) ? sig2 / (y - lxf) : y + lxf;
    const J7_ iR1 = 1.0 / R1, iR2 = 1.0 / R2;
    // Radial terms without the rho -> +-1 cancellation (radii of very different size near 0 or 180 deg; see
    // velocities() in glam.hpp). Not for short chords, where the 1/c^2 factors of the rewritten form amplify the
    // rounding of the derivatives; the plain form loses nothing there, since both radii are nearly equal.
    J7_ q1 = lymx - rho * lypx, q2 = lymx + rho * lypx;
    if (g.c > 0.05 * (g.R1 + g.R2) && std::fabs(val(rho)) > 0.5) {
        const bool neg = val(rho) < 0;
        const J7_ w = 2.0 * gap / (c * (c + (neg ? -dR : dR))) * lypx;  // (1 - |rho|) lypx
        const J7_ A = 2.0 * ly - w, B = w - 2.0 * X;
        q1 = neg ? A : B; q2 = neg ? B : A;
    }
    const J7_ vr1 = gamma * q1 * iR1;
    const J7_ vr2 = -gamma * q2 * iR2;
    // Transverse coefficient vt / |h|. For r1.r2 > 0, |h| cancels analytically
    // (sigma_r = |h| sqrt(2 / (R1 R2 + r1.r2)) / c), so vt/|h| stays smooth as theta -> 0 and its
    // derivatives keep full accuracy; near theta = pi the plane itself is undefined.
    const J7_ vth = val(dot) > 0 ? gamma * ypl * sqrt(2.0 / (rr + dot)) * ic : gamma * sigma_r * ypl / hn;
    const J7_ a1 = vr1 * iR1, b1 = g.sgn * vth * iR1 * iR1;
    const J7_ a2 = vr2 * iR2, b2 = g.sgn * vth * iR2 * iR2;
    const J7_ t1[3] = {h[1] * R1v[2] - h[2] * R1v[1], h[2] * R1v[0] - h[0] * R1v[2], h[0] * R1v[1] - h[1] * R1v[0]};
    const J7_ t2[3] = {h[1] * R2v[2] - h[2] * R2v[1], h[2] * R2v[0] - h[0] * R2v[2], h[0] * R2v[1] - h[1] * R2v[0]};
    J7_ out[6];
    for (int j = 0; j < 3; ++j) { out[j] = a1 * R1v[j] + b1 * t1[j]; out[3 + j] = a2 * R2v[j] + b2 * t2[j]; }
    velocities(g, x, v1, v2);  // output values from the standard (accurate) path
    for (int j = 0; j < 6; ++j) {
        for (int i = 0; i < 7; ++i) dz[j][i] = out[j].g[i];
        if constexpr (kSecond)
        if (d2z)
            for (int i = 0; i < 7; ++i)
                for (int k = 0; k < 7; ++k) d2z[(j * 7 + i) * 7 + k] = out[j].H[i][k];
    }
    return 1;
}

// Exact derivatives for one solution. M = 0: branch ignored; M >= 1: branch -1 = short-period
// (x < x_M), +1 = long-period (x > x_M). Outputs v1, v2; dz[j][i] = dz_j/dy_i (j: v1x..v2z, i: r1x..r2z, tof);
// d2z (optional, may be null) = d2z_j/dy_i dy_k stored as d2z[(j*7 + i)*7 + k].
// Returns 1 on success, 0 if the requested solution does not exist, -1 on bad input.
inline int solve_sens_generic(const double r1[3], const double r2[3], double tof, double mu, bool cw, int M, int branch,
                      double v1[3], double v2[3], double dz[6][7], double* d2z) {
    return solve_sens_impl<J7, true>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, d2z);
}

// First-order only (cheaper): same outputs without d2z.
inline int solve_sens1_generic(const double r1[3], const double r2[3], double tof, double mu, bool cw, int M, int branch,
                       double v1[3], double v2[3], double dz[6][7]) {
    return solve_sens_impl<J1<7>, false>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, nullptr);
}

// ------------------------------------------------------------------------------------------
// Fast path. Every scalar in the problem depends on the inputs only through the four
// invariants q = (R1 = |r1|, R2 = |r2|, D = r1.r2, tof), and the solution has the exact form
//     v1 = alpha1(q) r1 + beta1(q) r2,      v2 = alpha2(q) r2 + beta2(q) r1
// (using (r1 x r2) x r1 = R1^2 r2 - D r1 and (r1 x r2) x r2 = D r2 - R2^2 r1). So the jets only
// need 4 variables; derivatives with respect to y = (r1, r2, tof) are then assembled analytically.
// Values that the solver computes in cancellation-free form (c, |h|^2, R1 - R2) are injected as
// accurate jet values; their derivatives come from exact polynomial identities.
template <class JT> inline JT with_value(JT a, double v) { a.v = v; return a; }

template <class J4, bool kSecond>
inline int solve_sens_fast(const double r1[3], const double r2[3], double tof, double mu, bool cw, int M, int branch,
                           double v1[3], double v2[3], double dz[6][7], double* d2z, const double* nref = nullptr) {
    Geom g;
    if (!make_geom(r1, r2, tof, mu, cw, g, nref) || (nref && geom_ref_plane(g, r1, r2))) return -1;
    double x;
    if (M == 0) {
        if (root0(g, x) < 0) return -2;
    } else {
        double xl = 0, xr = 0;
        const int k = rootsM(g, M, branch < 0 ? -1 : 1, xl, xr);
        if (k != 2) return k;
        x = branch < 0 ? xl : xr;
    }
    velocities(g, x, v1, v2);  // output values from the standard (accurate) path
    const double Dd = r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2];
    const J4 R1 = J4::var(g.R1, 0), R2 = J4::var(g.R2, 1), D = J4::var(Dd, 2), TOF = J4::var(tof, 3);
    const J4 c = sqrt(with_value(R1 * R1 + R2 * R2 - 2.0 * D, g.c * g.c));
    const J4 s = 0.5 * (R1 + R2 + c);
    const J4 rr = R1 * R2;
    const J4 H2 = with_value(rr * rr - D * D, g.hn2);
    const J4 P = Dd >= 0 ? rr + D : H2 / (rr - D);
    const J4 lambda = g.sgn * sqrt(0.5 * P) / s;
    const J4 sig2 = c / s;
    const J4 T = TOF * sqrt(2.0 * mu / s) / s;
    const detail::XPartials xp = kSecond ? detail::x_partials(x, g.lambda, g.sig2, M * kPi, g.T)
                                         : detail::x_partials1(x, g.lambda, g.sig2, M * kPi, g.T);
    J4 X(x);
    for (int i = 0; i < 4; ++i) X.g[i] = xp.xl * lambda.g[i] + xp.xT * T.g[i];
    if constexpr (kSecond)
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                X.H[i][j] = xp.xll * lambda.g[i] * lambda.g[j] + xp.xlT * (lambda.g[i] * T.g[j] + T.g[i] * lambda.g[j]) +
                            xp.xTT * T.g[i] * T.g[j] + xp.xl * lambda.H[i][j] + xp.xT * T.H[i][j];
    const J4 gamma = sqrt(mu * s * 0.5);
    const J4 ic = 1.0 / c;
    const double dRv = -(g.dx * (r1[0] + r2[0]) + g.dy * (r1[1] + r2[1]) + g.dz * (r1[2] + r2[2])) / (g.R1 + g.R2);
    const J4 dRj = with_value(R1 - R2, dRv);
    const J4 rho = dRj * ic;
    const J4 gap = Dd > 0 ? H2 / (rr + D) : rr - D;
    const J4 sigma_r = sqrt(2.0 * gap) * ic;
    const J4 l2 = lambda * lambda;
    const J4 lxf = lambda * X;
    const J4 y = sqrt(sig2 + lxf * lxf);
    const J4 ly = lambda * y;
    const J4 nq = sig2 * (l2 - X * X * (1.0 + l2));
    const bool same = (g.lambda > 0) == (x > 0);
    const J4 lymx = same ? nq / (ly + X) : ly - X;
    const J4 lypx = same ? ly + X : nq / (ly - X);
    const J4 ypl = (val(lxf) < 0) ? sig2 / (y - lxf) : y + lxf;
    const J4 iR1 = 1.0 / R1, iR2 = 1.0 / R2;
    // radial terms without the rho -> +-1 cancellation (see velocities() in glam.hpp)
    J4 q1, q2;
    if (val(rho) < -0.5) {
        const J4 opr = 2.0 * gap / (c * (c - dRj));
        q1 = 2.0 * ly - opr * lypx; q2 = -2.0 * X + opr * lypx;
    } else if (val(rho) > 0.5) {
        const J4 omr = 2.0 * gap / (c * (c + dRj));
        q1 = -2.0 * X + omr * lypx; q2 = 2.0 * ly - omr * lypx;
    } else {
        q1 = lymx - rho * lypx; q2 = lymx + rho * lypx;
    }
    const J4 vr1 = gamma * q1 * iR1;
    const J4 vr2 = -gamma * q2 * iR2;
    // vt / |h| without the 1/|h| factor when r1.r2 > 0 (see solve_sens_impl)
    const J4 vth = Dd > 0 ? gamma * ypl * sqrt(2.0 / (rr + D)) * ic : gamma * sigma_r * ypl / sqrt(H2);
    const J4 a1 = vr1 * iR1, b1 = g.sgn * vth * iR1 * iR1;
    const J4 a2 = vr2 * iR2, b2 = g.sgn * vth * iR2 * iR2;
    // v1 = a1 r1 + b1 t1,  v2 = a2 r2 + b2 t2,  with t1 = h x r1 = R1^2 r2 - D r1 and
    // t2 = h x r2 = D r2 - R2^2 r1. The scalars a, b go through the 4-invariant jets; the vectors
    // t1, t2 have exact polynomial derivatives (no large-term cancellation, unlike expanding
    // v1 = (a1 - b1 D) r1 + b1 R1^2 r2).
    const J4* AB[2][2] = {{&a1, &b1}, {&a2, &b2}};
    // invariant gradients G[q][i] (q: R1, R2, D, tof)
    double G[4][7] = {};
    for (int k = 0; k < 3; ++k) { G[0][k] = r1[k] / g.R1; G[1][3 + k] = r2[k] / g.R2; G[2][k] = r2[k]; G[2][3 + k] = r1[k]; }
    G[3][6] = 1.0;
    // y-gradients sg and y-Hessians sH of the scalars a1, b1, a2, b2:
    //   sg = G^T f.g ;  sH = G^T f.H G + f_R1 d2R1 + f_R2 d2R2 + f_D d2D
    double sg[2][2][7], sH[2][2][7][7];
    for (int o = 0; o < 2; ++o)
        for (int e = 0; e < 2; ++e) {
            const J4& f = *AB[o][e];
            for (int i = 0; i < 7; ++i) sg[o][e][i] = f.g[0] * G[0][i] + f.g[1] * G[1][i] + f.g[2] * G[2][i] + f.g[3] * G[3][i];
            if constexpr (kSecond) {
                double HG[4][7];
                for (int q = 0; q < 4; ++q)
                    for (int i = 0; i < 7; ++i) HG[q][i] = f.H[q][0] * G[0][i] + f.H[q][1] * G[1][i] + f.H[q][2] * G[2][i] + f.H[q][3] * G[3][i];
                double (*S)[7] = sH[o][e];
                for (int i = 0; i < 7; ++i)
                    for (int k = 0; k < 7; ++k) S[i][k] = G[0][i] * HG[0][k] + G[1][i] * HG[1][k] + G[2][i] * HG[2][k] + G[3][i] * HG[3][k];
                const double c0 = f.g[0] / g.R1, c1 = f.g[1] / g.R2;
                for (int i = 0; i < 3; ++i)
                    for (int k = 0; k < 3; ++k) {
                        S[i][k] += c0 * ((i == k) - G[0][i] * G[0][k]);
                        S[3 + i][3 + k] += c1 * ((i == k) - G[1][3 + i] * G[1][3 + k]);
                    }
                for (int i = 0; i < 3; ++i) { S[i][3 + i] += f.g[2]; S[3 + i][i] += f.g[2]; }
            }
        }
    const double* h = g.h;
    const double t1[3] = {h[1] * r1[2] - h[2] * r1[1], h[2] * r1[0] - h[0] * r1[2], h[0] * r1[1] - h[1] * r1[0]};
    const double t2[3] = {h[1] * r2[2] - h[2] * r2[1], h[2] * r2[0] - h[0] * r2[2], h[0] * r2[1] - h[1] * r2[0]};
    const double R1s = g.R1 * g.R1, R2s = g.R2 * g.R2;
    for (int j = 0; j < 6; ++j) {
        const int o = j / 3, m = j % 3;
        const double* u = o == 0 ? r1 : r2;     // v_o = A u + B t_o
        const double* tv = o == 0 ? t1 : t2;
        const int iu = (o == 0 ? 0 : 3) + m;
        const double A = AB[o][0]->v, B = AB[o][1]->v;
        // exact derivatives of t_o[m]:  t1 = R1^2 r2 - D r1,  t2 = D r2 - R2^2 r1
        double dtv[7] = {};
        for (int a = 0; a < 3; ++a) {
            if (o == 0) { dtv[a] = 2 * r1[a] * r2[m] - r2[a] * r1[m] - (a == m) * Dd; dtv[3 + a] = R1s * (a == m) - r1[a] * r1[m]; }
            else { dtv[a] = r2[a] * r2[m] - R2s * (a == m); dtv[3 + a] = r1[a] * r2[m] + Dd * (a == m) - 2 * r2[a] * r1[m]; }
        }
        for (int i = 0; i < 7; ++i) dz[j][i] = u[m] * sg[o][0][i] + tv[m] * sg[o][1][i] + B * dtv[i];
        dz[j][iu] += A;
        if constexpr (kSecond)
            if (d2z) {
                double* Hj = d2z + j * 49;
                const double (*SA)[7] = sH[o][0];
                const double (*SB)[7] = sH[o][1];
                const double* gA = sg[o][0];
                const double* gB = sg[o][1];
                for (int i = 0; i < 7; ++i)
                    for (int k = 0; k < 7; ++k) Hj[i * 7 + k] = u[m] * SA[i][k] + tv[m] * SB[i][k] + gB[i] * dtv[k] + gB[k] * dtv[i];
                for (int i = 0; i < 7; ++i) { Hj[i * 7 + iu] += gA[i]; Hj[iu * 7 + i] += gA[i]; }
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        if (o == 0) {
                            Hj[a * 7 + b] += B * (2.0 * (a == b) * r2[m] - r2[a] * (b == m) - r2[b] * (a == m));
                            const double x12 = B * (2.0 * r1[a] * (b == m) - (a == b) * r1[m] - r1[b] * (a == m));
                            Hj[a * 7 + 3 + b] += x12; Hj[(3 + b) * 7 + a] += x12;
                        } else {
                            const double x12 = B * ((a == b) * r2[m] + r2[a] * (b == m) - 2.0 * r2[b] * (a == m));
                            Hj[a * 7 + 3 + b] += x12; Hj[(3 + b) * 7 + a] += x12;
                            Hj[(3 + a) * 7 + 3 + b] += B * (r1[a] * (b == m) + r1[b] * (a == m) - 2.0 * (a == b) * r1[m]);
                        }
                    }
            }
    }
    return 1;
}

// Exact first and second derivatives (see the header comment). d2z may be null.
// The 4-invariant chain rule amplifies rounding by ~R/c and ~R1 R2/|r1 x r2|, so geometries with a
// short chord or a transfer angle near 0, pi or 2 pi use the generic 7-variable jets instead.
inline bool sens_well_conditioned(const double r1[3], const double r2[3]) {
    const double R1 = std::sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    const double R2 = std::sqrt(r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2]);
    const double d[3] = {r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]};
    const double c = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    const double h[3] = {r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]};
    const double hn = std::sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]);
    return c > 0.05 * (R1 + R2) && hn > 0.05 * R1 * R2;
}

inline int solve_sens(const double r1[3], const double r2[3], double tof, double mu, bool cw, int M, int branch,
                      double v1[3], double v2[3], double dz[6][7], double* d2z, const double* nref = nullptr) {
    if (!sens_well_conditioned(r1, r2)) {
        if (!d2z) return solve_sens_impl<J1<7>, false>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, nullptr, nref);
        return solve_sens_impl<J2<7>, true>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, d2z, nref);
    }
    if (!d2z) return solve_sens_fast<J1<4>, false>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, nullptr, nref);
    return solve_sens_fast<J2<4>, true>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, d2z, nref);
}
// First-order only.
inline int solve_sens1(const double r1[3], const double r2[3], double tof, double mu, bool cw, int M, int branch,
                       double v1[3], double v2[3], double dz[6][7]) {
    if (!sens_well_conditioned(r1, r2)) return solve_sens_impl<J1<7>, false>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, nullptr);
    return solve_sens_fast<J1<4>, false>(r1, r2, tof, mu, cw, M, branch, v1, v2, dz, nullptr);
}

}  // namespace glam
