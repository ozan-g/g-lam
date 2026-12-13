// Mission-scenario test sets (docs/scenarios.md). Each scenario writes, in canonical units
// (mu = 1, distance unit L, time unit sqrt(L^3/mu)):
//   data/scenarios/<name>_zero.bin      zero-rev problems, natural (grid/sequential) order, for timing
//   data/scenarios/<name>_zero_acc.bin  random subset of 3000 for the 60-digit accuracy check
//   data/scenarios/<name>_mrev.bin      (multi-rev scenarios) one record per (problem, M) for every
//                                        M = 1 .. floor(T/pi) (the candidate set; Corollary 4 of
//                                        docs/tmin_bound.md), M <= 50
//   data/scenarios/<name>_mrev_acc.bin  random subset of 3000
// Record formats as in cases.hpp / gencases_mrev (8 or 9 doubles). theta = prograde transfer angle.
//
// Scenarios
//   earth_mars, earth_venus, earth_jupiter
//       porkchop grids: 1000 departure dates (2026-01-01 .. 2034-01-01) x 500 times of flight;
//       planet positions from JPL's "Approximate Positions of the Planets", Table 1 (Standish;
//       mean ecliptic and equinox of J2000, valid 1800-2050), data/scenarios/src/.
//   jupiter_moons
//       transfers between the Galilean moons (circular orbits at their mean distances, small
//       inclinations, random phases), 20,000 problems, TOF 0.1 .. 10 days, multi-rev to M = 50.
//   leo_debris  (SYNTHETIC, physically realistic)
//       a breakup cloud modelled on Iridium 33 (parent orbit h = 777 km, e = 0.0002), 1000
//       fragments with isotropic delta-v, log-normal magnitude (median 50 m/s, factor 2), two-body
//       propagation (J2 and drag ignored); transfers between random fragment pairs,
//       TOF 10 min .. 24 h (up to ~14 revolutions). Frame: parent orbit plane = xy.
//   geo  (SYNTHETIC, physically realistic)
//       (a) short-arc orbit determination: one satellite observed twice, dt 1 min .. 3 h
//       (b) slot relocation between GEO slots 0.1 .. 10 deg apart, TOF 0.5 .. 5 days (multi-rev)
//       satellites with a = 42164 km +- 5 km, e = 1e-4 .. 1e-3, i = 0.01 .. 0.1 deg.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

using V3 = std::array<double, 3>;
struct Rec { V3 r1, r2; double tof, theta; int M; };

static double norm(const V3& a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
static double prograde_angle(const V3& a, const V3& b) {
    const V3 h = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    const double th = std::atan2(norm(h), a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
    return h[2] >= 0 ? th : 2 * M_PI - th;
}
static double kepler_E(double M, double e) {
    M = std::remainder(M, 2 * M_PI);
    double E = e < 0.8 ? M : M_PI;
    for (int k = 0; k < 60; ++k) {
        const double d = (E - e * std::sin(E) - M) / (1 - e * std::cos(E));
        E -= d;
        if (std::fabs(d) < 1e-15) break;
    }
    return E;
}
// position from classical elements (angles in rad), mean anomaly M
static V3 pos_from_elements(double a, double e, double inc, double raan, double argp, double M) {
    const double E = kepler_E(M, e);
    const double xp = a * (std::cos(E) - e), yp = a * std::sqrt(1 - e * e) * std::sin(E);
    const double co = std::cos(argp), so = std::sin(argp), cO = std::cos(raan), sO = std::sin(raan), ci = std::cos(inc), si = std::sin(inc);
    return {(co * cO - so * sO * ci) * xp + (-so * cO - co * sO * ci) * yp,
            (co * sO + so * cO * ci) * xp + (-so * sO + co * cO * ci) * yp,
            (so * si) * xp + (co * si) * yp};
}

// ---- JPL approximate planetary elements, Table 1 (1800-2050), values as published -------------
struct Planet { const char* name; double a, e, I, L, wbar, node, da, de, dI, dL, dwbar, dnode; };
static const Planet kPlanets[] = {
    {"venus", 0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255,
     0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418},
    {"earth", 1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0,
     0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0},
    {"mars", 1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891,
     0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343},
    {"jupiter", 5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909,
     -0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106},
};
static V3 planet_pos(const Planet& p, double jd) {  // heliocentric ecliptic J2000, au
    const double T = (jd - 2451545.0) / 36525.0, d2r = M_PI / 180;
    const double a = p.a + p.da * T, e = p.e + p.de * T, I = (p.I + p.dI * T) * d2r;
    const double L = (p.L + p.dL * T) * d2r, wbar = (p.wbar + p.dwbar * T) * d2r, node = (p.node + p.dnode * T) * d2r;
    return pos_from_elements(a, e, I, node, wbar - node, L - wbar);
}
static const Planet& planet(const std::string& n) { for (auto& p : kPlanets) if (n == p.name) return p; return kPlanets[0]; }

static void write(const std::string& path, const std::vector<Rec>& v, bool mrev) {
    FILE* f = std::fopen(path.c_str(), "wb");
    const int64_t n = (int64_t)v.size();
    std::fwrite(&n, 8, 1, f);
    for (auto& k : v) {
        const double rec[9] = {k.r1[0], k.r1[1], k.r1[2], k.r2[0], k.r2[1], k.r2[2], k.tof, k.theta, (double)k.M};
        std::fwrite(rec, 8, mrev ? 9 : 8, f);
    }
    std::fclose(f);
    std::printf("%s: %lld records\n", path.c_str(), (long long)n);
}
static std::vector<Rec> sample(std::vector<Rec> v, size_t k, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::shuffle(v.begin(), v.end(), rng);
    if (v.size() > k) v.resize(k);
    return v;
}
// non-dimensional T = sqrt(2 mu / s^3) t for the M-candidate bound (mu = 1)
static double Tnd(const Rec& k) {
    const double R1 = norm(k.r1), R2 = norm(k.r2);
    const V3 d = {k.r2[0] - k.r1[0], k.r2[1] - k.r1[1], k.r2[2] - k.r1[2]};
    const double s = 0.5 * (R1 + R2 + norm(d));
    return std::sqrt(2.0 / (s * s * s)) * k.tof;
}
static void emit(const std::string& dir, const std::string& name, const std::vector<Rec>& zero, bool with_mrev, int Mcap = 50) {
    write(dir + name + "_zero.bin", zero, false);
    write(dir + name + "_zero_acc.bin", sample(zero, 3000, 11), false);
    if (!with_mrev) return;
    std::vector<Rec> mr;
    for (auto k : zero) {
        const int Mmax = std::min(Mcap, (int)std::floor(Tnd(k) / M_PI));
        for (int M = 1; M <= Mmax; ++M) { k.M = M; mr.push_back(k); }
    }
    write(dir + name + "_mrev.bin", mr, true);
    write(dir + name + "_mrev_acc.bin", sample(mr, 3000, 12), true);
}

int main(int argc, char** argv) {
    const std::string dir = argc > 1 ? argv[1] : "data/scenarios/";
    std::mt19937_64 rng(2026);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    auto lu = [&](double lo, double hi) { return std::exp(std::log(lo) + (std::log(hi) - std::log(lo)) * U(rng)); };

    // ---- heliocentric porkchops: distance unit 1 au, mu_sun -> time unit sqrt(au^3/mu) ----------
    {
        const double AU = 1.495978707e8, MU = 1.32712440018e11;           // km, km^3/s^2
        const double tu_days = std::sqrt(AU * AU * AU / MU) / 86400.0;      // 58.13 days
        const double jd0 = 2461041.5;                                       // 2026-01-01
        struct P { const char* name; const char* to; double t0, t1; bool mrev; };
        const P pc[] = {{"earth_mars", "mars", 60, 600, false}, {"earth_venus", "venus", 40, 400, false},
                        {"earth_jupiter", "jupiter", 300, 2500, false}};
        for (auto& c : pc) {
            std::vector<Rec> v;
            const Planet &E = planet("earth"), &T = planet(c.to);
            for (int i = 0; i < 1000; ++i) {
                const double jd = jd0 + i * (2922.0 / 1000.0);
                const V3 r1 = planet_pos(E, jd);
                for (int j = 0; j < 500; ++j) {
                    const double tof_d = c.t0 + (c.t1 - c.t0) * j / 499.0;
                    Rec k{r1, planet_pos(T, jd + tof_d), tof_d / tu_days, 0, 0};
                    k.theta = prograde_angle(k.r1, k.r2);
                    v.push_back(k);
                }
            }
            emit(dir, c.name, v, c.mrev);
        }
    }
    // ---- Galilean moons: distance unit 1e6 km, mu_Jupiter -----------------------------------------
    {
        const double L = 1e6, MU = 1.26686534e8;
        const double tu_days = std::sqrt(L * L * L / MU) / 86400.0;
        struct Moon { double a, inc; };
        const Moon moons[4] = {{421.8e3, 0.04}, {671.1e3, 0.47}, {1070.4e3, 0.18}, {1882.7e3, 0.19}};
        double raan[4], ph[4];
        for (int m = 0; m < 4; ++m) { raan[m] = 2 * M_PI * U(rng); ph[m] = 2 * M_PI * U(rng); }
        auto mpos = [&](int m, double t_days) {
            const double n = std::sqrt(MU / std::pow(moons[m].a, 3)) * 86400.0;  // rad/day
            return pos_from_elements(moons[m].a / L, 0.0, moons[m].inc * M_PI / 180, raan[m], 0.0, ph[m] + n * t_days);
        };
        std::vector<Rec> v;
        for (int i = 0; i < 20000; ++i) {
            const int a = (int)(4 * U(rng)); int b = (int)(3 * U(rng)); if (b >= a) ++b;
            const double t0 = 30 * U(rng), tof = lu(0.1, 10.0);
            Rec k{mpos(a, t0), mpos(b, t0 + tof), tof / tu_days, 0, 0};
            k.theta = prograde_angle(k.r1, k.r2);
            v.push_back(k);
        }
        emit(dir, "jupiter_moons", v, true);
    }
    // ---- synthetic LEO breakup cloud (Iridium-33-like), distance unit 7000 km, mu_Earth ----------
    {
        const double L = 7000.0, MU = 398600.4418, tu_s = std::sqrt(L * L * L / MU);
        const double a0 = 6378.137 + 777.0, e0 = 0.0002;
        // parent state at the breakup point (perigee, frame = parent orbit plane)
        const double rp = a0 * (1 - e0), vp = std::sqrt(MU * (2 / rp - 1 / a0));
        struct Frag { double a, e, inc, raan, argp, M0, n; };
        std::vector<Frag> fr;
        std::normal_distribution<double> N(0.0, 1.0);
        while (fr.size() < 1000) {
            const double dv = 0.05 * std::exp(std::log(2.0) * N(rng));  // km/s, median 50 m/s
            const double z = 2 * U(rng) - 1, phi = 2 * M_PI * U(rng), q = std::sqrt(1 - z * z);
            const V3 r = {rp, 0, 0}, v = {dv * q * std::cos(phi), vp + dv * q * std::sin(phi), dv * z};
            // state -> elements
            const double R = norm(r), v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            const double a = 1 / (2 / R - v2 / MU);
            if (!(a > 6378.137 + 150)) continue;
            const V3 h = {r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0]};
            const double hn = norm(h);
            const V3 ev = {(v[1] * h[2] - v[2] * h[1]) / MU - r[0] / R, (v[2] * h[0] - v[0] * h[2]) / MU - r[1] / R, (v[0] * h[1] - v[1] * h[0]) / MU - r[2] / R};
            const double e = norm(ev);
            if (!(e < 0.2) || a * (1 - e) < 6378.137 + 150) continue;
            const double inc = std::acos(h[2] / hn);
            const double raan = std::atan2(h[0], -h[1]);
            const V3 nn = {std::cos(raan), std::sin(raan), 0};
            const V3 hx = {h[0] / hn, h[1] / hn, h[2] / hn};
            const V3 nxh = {hx[1] * nn[2] - hx[2] * nn[1], hx[2] * nn[0] - hx[0] * nn[2], hx[0] * nn[1] - hx[1] * nn[0]};
            const double argp = std::atan2(ev[0] * nxh[0] + ev[1] * nxh[1] + ev[2] * nxh[2], ev[0] * nn[0] + ev[1] * nn[1]);
            const double nu = std::atan2(r[0] * nxh[0] + r[1] * nxh[1] + r[2] * nxh[2], r[0] * nn[0] + r[1] * nn[1]) - argp;
            const double E0 = 2 * std::atan(std::sqrt((1 - e) / (1 + e)) * std::tan(nu / 2));
            fr.push_back({a, e, inc, raan, argp, E0 - e * std::sin(E0), std::sqrt(MU / (a * a * a))});
        }
        auto fpos = [&](const Frag& f, double t) {
            const V3 p = pos_from_elements(f.a, f.e, f.inc, f.raan, f.argp, f.M0 + f.n * t);
            return V3{p[0] / L, p[1] / L, p[2] / L};
        };
        std::vector<Rec> v;
        for (int i = 0; i < 20000; ++i) {
            const int a = (int)(1000 * U(rng)); int b = (int)(999 * U(rng)); if (b >= a) ++b;
            const double t0 = 86400.0 * 30 * U(rng), tof = lu(600.0, 86400.0);
            Rec k{fpos(fr[a], t0), fpos(fr[b], t0 + tof), tof / tu_s, 0, 0};
            k.theta = prograde_angle(k.r1, k.r2);
            v.push_back(k);
        }
        emit(dir, "leo_debris", v, true);
    }
    // ---- synthetic GEO belt, distance unit 42164 km, mu_Earth -------------------------------------
    {
        const double L = 42164.0, MU = 398600.4418, tu_s = std::sqrt(L * L * L / MU);
        auto sat = [&]() {
            struct S { double a, e, inc, raan, argp, M0, n; } s;
            s.a = 42164.0 + 10 * (U(rng) - 0.5); s.e = lu(1e-4, 1e-3); s.inc = lu(0.01, 0.1) * M_PI / 180;
            s.raan = 2 * M_PI * U(rng); s.argp = 2 * M_PI * U(rng); s.M0 = 2 * M_PI * U(rng); s.n = std::sqrt(MU / std::pow(s.a, 3));
            return s;
        };
        std::vector<Rec> iod, reloc;
        for (int i = 0; i < 20000; ++i) {  // (a) same satellite, two observations
            auto s = sat();
            const double t0 = 86400.0 * U(rng), dt = lu(60.0, 3 * 3600.0);
            const V3 p1 = pos_from_elements(s.a / L, s.e, s.inc, s.raan, s.argp, s.M0 + s.n * t0);
            const V3 p2 = pos_from_elements(s.a / L, s.e, s.inc, s.raan, s.argp, s.M0 + s.n * (t0 + dt));
            Rec k{p1, p2, dt / tu_s, 0, 0}; k.theta = prograde_angle(k.r1, k.r2); iod.push_back(k);
        }
        for (int i = 0; i < 20000; ++i) {  // (b) relocation from one slot to a slot 0.1..10 deg away
            auto s = sat(); auto d = sat();
            const double dl = lu(0.1, 10.0) * M_PI / 180 * (U(rng) < 0.5 ? -1 : 1);
            const double tof = 86400.0 * lu(0.5, 5.0);
            const V3 p1 = pos_from_elements(s.a / L, s.e, s.inc, s.raan, s.argp, s.M0);
            // target slot: same mean longitude drift as the departure satellite, offset by dl at arrival
            const V3 p2 = pos_from_elements(d.a / L, d.e, d.inc, s.raan, s.argp, s.M0 + s.n * tof + dl);
            Rec k{p1, p2, tof / tu_s, 0, 0}; k.theta = prograde_angle(k.r1, k.r2); reloc.push_back(k);
        }
        emit(dir, "geo_iod", iod, false);
        emit(dir, "geo_reloc", reloc, true);
    }
    return 0;
}
