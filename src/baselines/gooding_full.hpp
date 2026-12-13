// SPDX-License-Identifier: BSD-3-Clause
// Licence and notice: LICENSES/BSD-3-Clause_Fortran-Astrodynamics-Toolkit.txt. Benchmark harness only.
// Line-by-line C++ port of R. H. Gooding's Lambert routines VLAMB / XLAMB / TLAMB
// (Gooding 1990, CMDA 48:145-165), transcribed from the Fortran Astrodynamics Toolkit's
// lambert_module.f90 (Jacob Williams, BSD-3; includes the Klumpp modification noted there).
//
// Only the driver differs from that toolkit: the transfer angle is computed as
// atan2(|r1 x r2|, r1.r2), which is accurate everywhere, instead of acos(r1hat.r2hat),
// which loses accuracy near 0, pi and 2 pi. Gooding's algorithm takes the transfer angle
// as an input, so this is how a careful user calls it. The point is to benchmark
// Gooding's algorithm, not a weakness of a particular wrapper.
#pragma once
#include <cmath>

namespace gooding_full {

namespace detail {
inline double d8rt(double x) { return std::sqrt(std::sqrt(std::sqrt(x))); }

// n = -1: velocity-component mode (returns dt = qzminx, d2t = qzplx, d3t = zplqx)
// n = 0..3: t and up to n derivatives
inline void tlamb(int m, double q, double qsqfm1, double x, int n, double& t, double& dt, double& d2t, double& d3t) {
    const double sw = 0.4;
    const bool lm1 = n == -1, l1 = n >= 1, l2 = n >= 2, l3 = n == 3;
    const double qsq = q * q, xsq = x * x;
    const double u = (1.0 - x) * (1.0 + x);
    if (!lm1) { dt = 0; d2t = 0; d3t = 0; }
    if (lm1 || m > 0 || x < 0.0 || std::fabs(u) > sw) {
        const double y = std::sqrt(std::fabs(u));
        const double z = std::sqrt(qsqfm1 + qsq * xsq);
        const double qx = q * x;
        double a = 0, b = 0, aa = 0, bb = 0;
        if (qx <= 0.0) { a = z - qx; b = q * z - x; }
        if (qx < 0.0 && lm1) { aa = qsqfm1 / a; bb = qsqfm1 * (qsq * u - xsq) / b; }
        if ((qx == 0.0 && lm1) || qx > 0.0) { aa = z + qx; bb = q * z + x; }
        if (qx > 0.0) { a = qsqfm1 / aa; b = qsqfm1 * (qsq * u - xsq) / bb; }
        if (!lm1) {
            const double g = (qx * u >= 0.0) ? x * z + q * u : (xsq - qsq * u) / (x * z - q * u);
            const double f = a * y;
            if (x <= 1.0) {
                t = m * M_PI + std::atan2(f, g);
            } else if (f > sw) {
                t = std::log(f + g);
            } else {
                const double fg1 = f / (g + 1.0);
                double term = 2.0 * fg1;
                const double fg1sq = fg1 * fg1;
                t = term;
                double twoi1 = 1.0, told;
                int guard = 0;  // (added: the original loops forever if t is NaN)
                do { twoi1 += 2.0; term *= fg1sq; told = t; t = t + term / twoi1; } while (t != told && ++guard < 1000);
            }
            t = 2.0 * (t / y + b) / u;
            if (l1 && z != 0.0) {
                double qz = q / z;
                const double qz2 = qz * qz;
                qz = qz * qz2;
                dt = (3.0 * x * t - 4.0 * (a + qx * qsqfm1) / z) / u;
                if (l2) d2t = (3.0 * t + 5.0 * x * dt + 4.0 * qz * qsqfm1) / u;
                if (l3) d3t = (8.0 * dt + 7.0 * x * d2t - 12.0 * qz * qz2 * x * qsqfm1) / u;
            }
        } else {
            dt = b; d2t = bb; d3t = aa;
        }
    } else {
        double u0i = 1.0, u1i = 1.0, u2i = 1.0, u3i = 1.0;
        double term = 4.0, tq = q * qsqfm1, tqsum;
        int i = 0;
        tqsum = (q < 0.5) ? 1.0 - q * qsq : (1.0 / (1.0 + q) + q) * qsqfm1;
        double ttmold = term / 3.0;
        t = ttmold * tqsum;
        double told;
        while (true) {
            i = i + 1;
            const double p = i;
            u0i = u0i * u;
            if (l1 && i > 1) u1i = u1i * u;
            if (l2 && i > 2) u2i = u2i * u;
            if (l3 && i > 3) u3i = u3i * u;
            term = term * (p - 0.5) / p;
            tq = tq * qsq;
            tqsum = tqsum + tq;
            told = t;
            const double tterm = term / (2.0 * p + 3.0);
            double tqterm = tterm * tqsum;
            t = t - u0i * ((1.5 * p + 0.25) * tqterm / (p * p - 0.25) - ttmold * tq);
            ttmold = tterm;
            tqterm = tqterm * p;
            if (l1) dt = dt + tqterm * u1i;
            if (l2) d2t = d2t + tqterm * u2i * (p - 1.0);
            if (l3) d3t = d3t + tqterm * u3i * (p - 1.0) * (p - 2.0);
            if (i < n || (t != told && i < 1000)) continue;  // (added cap: original loops forever on NaN)
            break;
        }
        if (l3) d3t = 8.0 * x * (1.5 * d2t - xsq * d3t);
        if (l2) d2t = 2.0 * (2.0 * xsq * d2t - dt);
        if (l1) dt = -2.0 * x * dt;
        t = t / xsq;
    }
}

// returns n (number of solutions: 0, 1 or 2; -1 if t_min not located)
inline int xlamb(int m, double q, double qsqfm1, double tin, double& x, double& xpl) {
    const double tol = 3.0e-7, c0 = 1.7, c1 = 0.5, c2 = 0.03, c3 = 0.15, c41 = 1.0, c42 = 0.24;
    const double thr2 = std::atan2(qsqfm1, 2.0 * q) / M_PI;
    double t0, dt, d2t, d3t, tdiff, w, xm = 0, tmin = 0, tdiffm = 0, d2t2 = 0, t, tdiff0;
    int n;
    bool goto3 = false;
    if (m == 0) {
        n = 1;
        tlamb(m, q, qsqfm1, 0.0, 0, t0, dt, d2t, d3t);
        tdiff = tin - t0;
        if (tdiff <= 0.0) {
            x = t0 * tdiff / (-4.0 * tin);
        } else {
            x = -tdiff / (tdiff + 4.0);
            w = x + c0 * std::sqrt(2.0 * (1.0 - thr2));
            if (w < 0.0) x = x - std::sqrt(d8rt(-w)) * (x + std::sqrt(tdiff / (tdiff + 1.5 * t0)));
            w = 4.0 / (4.0 + tdiff);
            x = x * (1.0 + x * (c1 * w - c2 * x * std::sqrt(w)));
        }
    } else {
        xm = 1.0 / (1.5 * (m + 0.5) * M_PI);
        if (thr2 < 0.5) xm = d8rt(2.0 * thr2) * xm;
        if (thr2 > 0.5) xm = (2.0 - d8rt(2.0 - 2.0 * thr2)) * xm;
        int i;
        for (i = 1; i <= 12; ++i) {
            tlamb(m, q, qsqfm1, xm, 3, tmin, dt, d2t, d3t);
            if (d2t == 0.0) break;
            const double xmold = xm;
            xm = xm - dt * d2t / (d2t * d2t - dt * d3t / 2.0);
            const double xtest = std::fabs(xmold / xm - 1.0);
            if (xtest <= tol) break;
        }
        if (i > 12) return -1;
        tdiffm = tin - tmin;
        if (tdiffm < 0.0) return 0;
        if (tdiffm == 0.0) { x = xm; return 1; }
        n = 3;
        if (d2t == 0.0) d2t = 6.0 * m * M_PI;
        x = std::sqrt(tdiffm / (d2t / 2.0 + tdiffm / ((1.0 - xm) * (1.0 - xm))));
        w = xm + x;
        w = w * 4.0 / (4.0 + tdiffm) + (1.0 - w) * (1.0 - w);
        x = x * (1.0 - (1.0 + m + c41 * (thr2 - 0.5)) / (1.0 + c3 * m) * x * (c1 * w + c2 * x * std::sqrt(w))) + xm;
        d2t2 = d2t / 2.0;
        if (x >= 1.0) { n = 1; goto3 = true; }
    }
    for (int pass = 0; pass < 4; ++pass) {  // (the original 'goto 5' loop runs at most twice)
        if (!goto3) {
            for (int i = 1; i <= 3; ++i) {  // Halley
                tlamb(m, q, qsqfm1, x, 2, t, dt, d2t, d3t);
                t = tin - t;
                if (dt != 0.0) x = x + t * dt / (dt * dt + t * d2t / 2.0);
            }
            if (n != 3) return n;
            n = 2;
            xpl = x;
        }
        goto3 = false;
        tlamb(m, q, qsqfm1, 0.0, 0, t0, dt, d2t, d3t);
        tdiff0 = t0 - tmin;
        tdiff = tin - t0;
        if (tdiff <= 0) {
            x = xm - std::sqrt(tdiffm / (d2t2 - tdiffm * (d2t2 / tdiff0 - 1.0 / (xm * xm))));
        } else {
            x = -tdiff / (tdiff + 4.0);
            w = x + c0 * std::sqrt(2.0 * (1.0 - thr2));
            if (w < 0.0) x = x - std::sqrt(d8rt(-w)) * (x + std::sqrt(tdiff / (tdiff + 1.5 * t0)));
            w = 4.0 / (4.0 + tdiff);
            x = x * (1.0 + (1.0 + m + c42 * (thr2 - 0.5)) / (1.0 + c3 * m) * x * (c1 * w - c2 * x * std::sqrt(w)));
            if (x <= -1.0) {
                n = n - 1;
                if (n == 1) x = xpl;
            }
        }
    }
    return n;
}

// Gooding's VLAMB: radial/transverse velocity components for transfer angle th (incl. 2 pi m).
inline int vlamb(double gm, double r1, double r2, double th, double tdelt, double vri[2], double vti[2], double vrf[2], double vtf[2]) {
    double thr2 = th;
    int m = 0;
    while (thr2 > 2 * M_PI) { thr2 -= 2 * M_PI; m++; }
    thr2 = thr2 / 2.0;
    const double dr = r1 - r2, r1r2 = r1 * r2;
    const double sth = std::sin(thr2);
    const double r1r2th = 4.0 * r1r2 * sth * sth;
    const double csq = dr * dr + r1r2th;
    const double c = std::sqrt(csq);
    const double s = (r1 + r2 + c) / 2.0;
    const double gms = std::sqrt(gm * s / 2.0);
    const double qsqfm1 = c / s;
    const double q = std::sqrt(r1r2) * std::cos(thr2) / s;
    double rho, sig;
    if (c != 0.0) { rho = dr / c; sig = r1r2th / csq; } else { rho = 0.0; sig = 1.0; }
    const double t = 4.0 * gms * tdelt / (s * s);
    double x1, x2 = 0;
    const int n = xlamb(m, q, qsqfm1, t, x1, x2);
    for (int i = 1; i <= n; ++i) {
        const double x = (i == 1) ? x1 : x2;
        double unused, qzminx, qzplx, zplqx;
        tlamb(m, q, qsqfm1, x, -1, unused, qzminx, qzplx, zplqx);
        double vt2 = gms * zplqx * std::sqrt(sig);
        const double vr1 = gms * (qzminx - qzplx * rho) / r1;
        const double vt1 = vt2 / r1;
        const double vr2 = -gms * (qzminx + qzplx * rho) / r2;
        vt2 = vt2 / r2;
        vri[i - 1] = vr1; vti[i - 1] = vt1; vrf[i - 1] = vr2; vtf[i - 1] = vt2;
    }
    return n;
}
}  // namespace detail

// Prograde (counter-clockwise about +z) transfer with M complete revolutions.
// Returns the number of solutions n (0..2); solution i in v1[i], v2[i] (Gooding's ordering).
inline int solve(const double r1[3], const double r2[3], double tof, double mu, int M, double v1[2][3], double v2[2][3]) {
    const double R1 = std::sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    const double R2 = std::sqrt(r2[0] * r2[0] + r2[1] * r2[1] + r2[2] * r2[2]);
    double h[3] = {r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]};
    const double hn = std::sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2]);
    const double dot = r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2];
    if (!(hn > 0)) return 0;
    double th = std::atan2(hn, dot);         // in (0, pi)
    double nrm[3] = {h[0] / hn, h[1] / hn, h[2] / hn};
    if (h[2] < 0) { th = 2 * M_PI - th; for (double& q : nrm) q = -q; }
    th += 2 * M_PI * M;
    double vri[2], vti[2], vrf[2], vtf[2];
    const int n = detail::vlamb(mu, R1, R2, th, tof, vri, vti, vrf, vtf);
    const double i1[3] = {r1[0] / R1, r1[1] / R1, r1[2] / R1}, i2[3] = {r2[0] / R2, r2[1] / R2, r2[2] / R2};
    const double e1[3] = {nrm[1] * i1[2] - nrm[2] * i1[1], nrm[2] * i1[0] - nrm[0] * i1[2], nrm[0] * i1[1] - nrm[1] * i1[0]};
    const double e2[3] = {nrm[1] * i2[2] - nrm[2] * i2[1], nrm[2] * i2[0] - nrm[0] * i2[2], nrm[0] * i2[1] - nrm[1] * i2[0]};
    for (int i = 0; i < n && i < 2; ++i)
        for (int j = 0; j < 3; ++j) { v1[i][j] = vri[i] * i1[j] + vti[i] * e1[j]; v2[i][j] = vrf[i] * i2[j] + vtf[i] * e2[j]; }
    return n;
}

}  // namespace gooding_full
