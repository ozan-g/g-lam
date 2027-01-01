// g-lam unit tests (no external dependencies). Usage: test_glam <suite> [data_dir]
// Suites: known, status, reference, roundtrip, branches, scaling, units, plane, sensitivities, threads, near_minimum, short_flights, error_estimate, batch, sens_extreme, sens_attack, table_edges, backup, same_bits, linkage, all.
#include <glam/lambert.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

int g_fail = 0, g_checks = 0;
#define CHECK(cond, ...)                                              \
    do {                                                              \
        ++g_checks;                                                   \
        if (!(cond)) {                                                \
            ++g_fail;                                                 \
            std::printf("  FAIL %s:%d: %s  ", __FILE__, __LINE__, #cond); \
            std::printf(__VA_ARGS__);                                 \
            std::printf("\n");                                        \
        }                                                             \
    } while (0)

using glam::Vec3;
double norm(const Vec3& a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }
double reldiff(const Vec3& a, const Vec3& b) {
    return std::hypot(std::hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]) / norm(b);
}
Vec3 cross(const Vec3& a, const Vec3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// Semi-major axis from a state (vis-viva).
double sma(const Vec3& r, const Vec3& v, double mu) { return 1.0 / (2.0 / norm(r) - dot(v, v) / mu); }

// ------------------------------------------------------------------------------------- known
// Textbook examples (published digits; tolerance set by the printed precision).
void known() {
    {   // Curtis, Orbital Mechanics for Engineering Students, Example 5.2
        const Vec3 r1{5000, 10000, 2100}, r2{-14600, 2500, 7000};
        auto s = glam::solve(r1, r2, 3600.0, 398600.0);
        CHECK(s.ok(), "%s", glam::to_string(s.status));
        const Vec3 v1{-5.9925, 1.9254, 3.2456}, v2{-3.3125, -4.1966, -0.38529};
        CHECK(reldiff(s.v1, v1) < 2e-4, "v1 err %.2e", reldiff(s.v1, v1));
        CHECK(reldiff(s.v2, v2) < 2e-4, "v2 err %.2e", reldiff(s.v2, v2));
    }
    {   // Vallado, Fundamentals of Astrodynamics and Applications (4th ed.), Example 7-5
        const Vec3 r1{15945.34, 0, 0}, r2{12214.83899, 10249.46731, 0};
        auto s = glam::solve(r1, r2, 76.0 * 60.0, 398600.4418);
        CHECK(s.ok(), "%s", glam::to_string(s.status));
        const Vec3 v1{2.058913, 2.915965, 0}, v2{-3.451565, 0.910315, 0};
        CHECK(reldiff(s.v1, v1) < 2e-6, "v1 err %.2e", reldiff(s.v1, v1));
        CHECK(reldiff(s.v2, v2) < 2e-6, "v2 err %.2e", reldiff(s.v2, v2));
    }
    {   // quarter circle in canonical units: r1 = (1,0,0), r2 = (0,1,0), tof = pi/2 -> circular orbit
        auto s = glam::solve({1, 0, 0}, {0, 1, 0}, glam::kPi / 2, 1.0);
        CHECK(s.ok(), "%s", glam::to_string(s.status));
        CHECK(reldiff(s.v1, {0, 1, 0}) < 1e-14, "circular v1 err %.2e", reldiff(s.v1, {0, 1, 0}));
        CHECK(reldiff(s.v2, {-1, 0, 0}) < 1e-14, "circular v2 err %.2e", reldiff(s.v2, {-1, 0, 0}));
        // the same orbit with one extra revolution: tof = pi/2 + 2 pi, it is one of the M = 1 solutions
        auto a = glam::solve({1, 0, 0}, {0, 1, 0}, glam::kPi / 2 + 2 * glam::kPi, 1.0, {1, glam::Branch::short_period});
        auto b = glam::solve({1, 0, 0}, {0, 1, 0}, glam::kPi / 2 + 2 * glam::kPi, 1.0, {1, glam::Branch::long_period});
        CHECK(a.ok() && b.ok(), "M=1 statuses %d %d", (int)a.status, (int)b.status);
        const double ea = reldiff(a.v1, {0, 1, 0}), eb = reldiff(b.v1, {0, 1, 0});
        CHECK(std::min(ea, eb) < 1e-13, "circular M=1 err %.2e / %.2e", ea, eb);
    }
}

// ------------------------------------------------------------------------------------- status
void status() {
    using S = glam::Status;
    const Vec3 r1{1, 0, 0}, r2{0, 1, 0};
    const double nan = std::nan(""), inf = INFINITY;
    CHECK(glam::solve(r1, r2, 1.0, 1.0).status == S::ok, "baseline");
    CHECK(glam::solve({nan, 0, 0}, r2, 1.0, 1.0).status == S::invalid_input, "NaN r1");
    CHECK(glam::solve(r1, {0, inf, 0}, 1.0, 1.0).status == S::invalid_input, "inf r2");
    CHECK(glam::solve(r1, r2, 0.0, 1.0).status == S::invalid_input, "tof 0");
    CHECK(glam::solve(r1, r2, -1.0, 1.0).status == S::invalid_input, "tof < 0");
    CHECK(glam::solve(r1, r2, nan, 1.0).status == S::invalid_input, "tof NaN");
    CHECK(glam::solve(r1, r2, 1.0, 0.0).status == S::invalid_input, "mu 0");
    CHECK(glam::solve(r1, r2, 1.0, -1.0).status == S::invalid_input, "mu < 0");
    CHECK(glam::solve(r1, r2, 1.0, 1.0, {-1}).status == S::invalid_input, "M < 0");
    CHECK(glam::solve({0, 0, 0}, r2, 1.0, 1.0).status == S::invalid_input, "zero r1");
    CHECK(glam::solve(r1, {0, 0, 0}, 1.0, 1.0).status == S::invalid_input, "zero r2");
    CHECK(glam::solve(r1, {-2, 0, 0}, 1.0, 1.0).status == S::degenerate_geometry, "exactly 180 deg");
    CHECK(glam::solve(r1, {3, 0, 0}, 1.0, 1.0).status == S::degenerate_geometry, "exactly 0 deg");
    CHECK(glam::solve(r1, r1, 1.0, 1.0).status == S::degenerate_geometry, "r1 == r2");
    // collinear in random directions: the computed r1 x r2 is rounding residue, not exactly zero
    {
        std::mt19937_64 g(180);
        std::normal_distribution<double> N;
        const glam::Vec3 nz{0.3, -0.5, 0.8};
        for (double k : {-1.0, -2.0, 2.0, -3.3, 1.7, -1e3, 1e-3}) {
            int solved = 0, solved_plane = 0, solved_sens = 0, solved_all = 0;
            for (int i = 0; i < 2000; ++i) {
                const glam::Vec3 a{7000 * N(g), 7000 * N(g), 7000 * N(g)}, b{k * a[0], k * a[1], k * a[2]};
                glam::Options o;
                solved += glam::solve(a, b, 8000.0, 398600.4418).status != S::degenerate_geometry;
                solved_sens += glam::sensitivities(a, b, 8000.0, 398600.4418, {}, 1).status != S::degenerate_geometry;
                solved_all += glam::solve_all(a, b, 8000.0, 398600.4418, 2).status != S::degenerate_geometry;
                o.plane_normal = nz;
                solved_plane += glam::solve(a, b, 8000.0, 398600.4418, o).status == S::ok;
            }
            CHECK(solved == 0 && solved_sens == 0 && solved_all == 0, "collinear r2 = %g r1: %d %d %d not rejected", k, solved, solved_sens, solved_all);
            CHECK(solved_plane == (k < 0 ? 2000 : 0), "collinear r2 = %g r1 with a plane normal: %d solved", k, solved_plane);
        }
        // just outside rounding (1e-14 rad from 180 deg) is still solved
        CHECK(glam::solve({1, 0, 0}, {-1, 1e-14, 0}, 3.0, 1.0).status == S::ok, "1e-14 rad from 180 deg");
    }
    // T = 1 in these units is far below the minimum time for 5 revolutions (> 5 pi)
    CHECK(glam::solve(r1, r2, 1.0, 1.0, {5}).status == S::no_solution, "no 5-rev solution");
    CHECK(glam::max_revolutions(r1, r2, 1.0, 1.0) == 0, "max_revolutions short tof");
    // outputs are not touched on error
    double v1[3] = {7, 7, 7}, v2[3] = {7, 7, 7};
    CHECK(glam::solve(r1.data(), r2.data(), -1.0, 1.0, {}, v1, v2) == S::invalid_input, "pointer form");
    CHECK(v1[0] == 7 && v2[2] == 7, "outputs untouched");
    // sensitivities: bad order
    CHECK(glam::sensitivities(r1, r2, 1.0, 1.0, {}, 3).status == S::invalid_input, "order 3");
    // solve_all with negative Mmax
    CHECK(glam::solve_all(r1, r2, 1.0, 1.0, -1).status == S::invalid_input, "solve_all Mmax < 0");
    CHECK(glam::solve_all(r1, {-1, 0, 0}, 1.0, 1.0, 3).status == S::degenerate_geometry, "solve_all collinear");
    for (int s = 0; s <= 4; ++s) CHECK(std::strlen(glam::to_string((S)s)) > 1, "message %d", s);
    CHECK(std::strcmp(glam::version(), GLAM_VERSION_STRING) == 0, "version");
}

// ------------------------------------------------------------------------------------- reference
struct Row { std::string set; int M, branch, exists; double r1[3], r2[3], tof, v1[3], v2[3], tol; };

std::vector<Row> read_reference(const std::string& dir) {
    std::ifstream f(dir + "/reference.csv");
    std::vector<Row> rows;
    std::string line;
    bool header = false;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (!header) { header = true; continue; }
        std::stringstream ss(line);
        std::string tok;
        std::vector<std::string> t;
        while (std::getline(ss, tok, ',')) t.push_back(tok);
        if (t.size() != 18) continue;
        Row r;
        r.set = t[0]; r.M = std::stoi(t[1]); r.branch = std::stoi(t[2]); r.exists = std::stoi(t[3]);
        for (int i = 0; i < 3; ++i) { r.r1[i] = std::stod(t[4 + i]); r.r2[i] = std::stod(t[7 + i]); }
        r.tof = std::stod(t[10]);
        for (int i = 0; i < 3; ++i) { r.v1[i] = std::stod(t[11 + i]); r.v2[i] = std::stod(t[14 + i]); }
        r.tol = std::stod(t[17]);
        rows.push_back(r);
    }
    return rows;
}

void reference(const std::string& dir) {
    const auto rows = read_reference(dir);
    CHECK(rows.size() > 3000, "reference rows read: %zu (data dir %s)", rows.size(), dir.c_str());
    double worst = 0;
    int bad = 0;
    for (const Row& r : rows) {
        glam::Options o;
        o.revolutions = r.M;
        o.branch = r.branch < 0 ? glam::Branch::short_period : glam::Branch::long_period;
        double v1[3], v2[3];
        const glam::Status st = glam::solve(r.r1, r.r2, r.tof, 1.0, o, v1, v2);
        if (!r.exists) {
            if (st != glam::Status::no_solution && ++bad <= 10)
                std::printf("  %s M=%d: expected no_solution, got %d\n", r.set.c_str(), r.M, (int)st);
            CHECK(st == glam::Status::no_solution, "existence %s", r.set.c_str());
            continue;
        }
        CHECK(st == glam::Status::ok, "%s M=%d branch=%d status %d", r.set.c_str(), r.M, r.branch, (int)st);
        if (st != glam::Status::ok) continue;
        const Vec3 a{v1[0], v1[1], v1[2]}, b{v2[0], v2[1], v2[2]};
        const double e = std::max(reldiff(a, {r.v1[0], r.v1[1], r.v1[2]}), reldiff(b, {r.v2[0], r.v2[1], r.v2[2]}));
        worst = std::max(worst, e / r.tol);
        CHECK(e <= r.tol, "%s M=%d branch=%d err %.3e > tol %.1e", r.set.c_str(), r.M, r.branch, e, r.tol);
    }
    std::printf("  %zu reference rows, worst error / tolerance = %.3f\n", rows.size(), worst);
}

// ------------------------------------------------------------------------------------- error estimate
void error_estimate(const std::string& dir) {
    double worst = 0;
    int n = 0;
    for (const Row& r : read_reference(dir)) {
        if (!r.exists) continue;
        glam::Options o;
        o.revolutions = r.M;
        o.branch = r.branch < 0 ? glam::Branch::short_period : glam::Branch::long_period;
        const Vec3 r1{r.r1[0], r.r1[1], r.r1[2]}, r2{r.r2[0], r.r2[1], r.r2[2]};
        const glam::Result s = glam::solve(r1, r2, r.tof, 1.0, o);
        const double est = glam::error_estimate(r1, r2, r.tof, 1.0, o);
        const double e = std::max(reldiff(s.v1, {r.v1[0], r.v1[1], r.v1[2]}), reldiff(s.v2, {r.v2[0], r.v2[1], r.v2[2]}));
        CHECK(e <= est, "%s M=%d branch=%d err %.3e > estimate %.3e", r.set.c_str(), r.M, r.branch, e, est);
        CHECK(est >= 8 * 2.2e-16, "%s estimate %.3e below rounding", r.set.c_str(), est);
        worst = std::max(worst, e / est);
        ++n;
    }
    CHECK(n > 2000, "%d rows", n);
    std::printf("  %d solutions, worst error / estimate = %.3f\n", n, worst);
    const Vec3 a{1, 0.2, -0.1}, b{-0.4, 1.3, 0.25};
    const double e0 = glam::error_estimate(a, b, 2.7, 1.0);
    CHECK(e0 > 0 && e0 < 1e-13, "well-conditioned problem: %.3e", e0);
    const double e1 = glam::error_estimate({1e-3, 2e-4, -1e-4}, {-4e-4, 1.3e-3, 2.5e-4}, 2.7 * std::sqrt(1e-9 / 4e14), 4e14);
    CHECK(std::fabs(e1 / e0 - 1) < 1e-9, "independent of units: %.17g %.17g", e0, e1);
    // 1e-10 rad from 180 deg the plane, and with it the velocity direction, is sensitive to the inputs
    CHECK(glam::error_estimate({0.6, 0.48, 0.64}, {-0.6 - 8e-11, -0.48 + 1e-10, -0.64}, 3.0, 1.0) > 1e3 * e0, "near 180 deg");
    CHECK(std::isnan(glam::error_estimate({1, 0, 0}, {-1, 0, 0}, 3.0, 1.0)), "180 deg");
    CHECK(std::isnan(glam::error_estimate(a, b, -1.0, 1.0)), "bad input");
    CHECK(std::isnan(glam::error_estimate(a, b, 1.0, 1.0, {5})), "no solution");
}

// ------------------------------------------------------------------------------------- roundtrip
// Problems constructed from known orbits in double precision (closed-form anomaly-to-time, no
// Lambert formulation involved): random size, mu, orientation, eccentricity, direction.
struct Orbit { Vec3 r1, v1, r2, v2; double tof, mu; bool retro; int M; };

Orbit make_orbit(std::mt19937_64& g, bool hyperbolic, int M) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    Orbit o;
    o.mu = std::pow(10.0, -3 + 25 * U(g));
    const double L = std::pow(10.0, -3 + 13 * U(g));
    const double e = hyperbolic ? 1.1 + 4.0 * U(g) : 0.9 * U(g);
    const double q = L * (0.5 + U(g));               // periapsis radius
    const double p = q * (1 + e);
    // orientation
    const double inc = std::acos(1 - 2 * U(g)), raan = 2 * glam::kPi * U(g), argp = 2 * glam::kPi * U(g);
    const double cO = std::cos(raan), sO = std::sin(raan), ci = std::cos(inc), si = std::sin(inc), cw = std::cos(argp), sw = std::sin(argp);
    const Vec3 P{cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si};
    const Vec3 Q{-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si};
    auto state = [&](double nu, Vec3& r, Vec3& v) {
        const double rr = p / (1 + e * std::cos(nu)), k = std::sqrt(o.mu / p);
        for (int i = 0; i < 3; ++i) {
            r[i] = rr * (std::cos(nu) * P[i] + std::sin(nu) * Q[i]);
            v[i] = k * (-std::sin(nu) * P[i] + (e + std::cos(nu)) * Q[i]);
        }
    };
    // time since periapsis
    auto tp = [&](double nu) {
        if (!hyperbolic) {
            const double a = p / (1 - e * e), E = 2 * std::atan(std::sqrt((1 - e) / (1 + e)) * std::tan(nu / 2));
            return (E - e * std::sin(E)) * std::sqrt(a * a * a / o.mu);
        }
        const double a = p / (e * e - 1), H = 2 * std::atanh(std::sqrt((e - 1) / (e + 1)) * std::tan(nu / 2));
        return (e * std::sinh(H) - H) * std::sqrt(a * a * a / o.mu);
    };
    double nu1, nu2;
    for (;;) {
        if (!hyperbolic) {
            nu1 = glam::kPi * (2 * U(g) - 1);
            const double dnu = 2 * glam::kPi * U(g);
            nu2 = nu1 + dnu;
            // stay away from the exactly singular transfer angles (tested separately)
            const double d = std::fmod(dnu, glam::kPi);
            if (d < 1e-3 || d > glam::kPi - 1e-3) continue;
            break;
        }
        const double nuinf = std::acos(-1 / e) * 0.97;
        nu1 = nuinf * (2 * U(g) - 1);
        nu2 = nu1 + (nuinf - nu1) * U(g);
        const double d = nu2 - nu1;
        if (d < 1e-3 || std::fabs(d - glam::kPi) < 1e-3) continue;
        break;
    }
    state(nu1, o.r1, o.v1);
    state(nu2, o.r2, o.v2);
    if (!hyperbolic) {
        const double a = p / (1 - e * e), T = 2 * glam::kPi * std::sqrt(a * a * a / o.mu);
        // anomalies wrap: E2 is in (-pi, pi]; add whole periods so that t2 > t1
        double t1 = tp(nu1), t2 = tp(std::remainder(nu2, 2 * glam::kPi));
        while (t2 <= t1) t2 += T;
        o.tof = t2 - t1 + M * T;
    } else {
        o.tof = tp(nu2) - tp(nu1);
    }
    o.M = M;
    // the angular momentum direction decides prograde/retrograde about +z
    o.retro = cross(o.r1, o.v1)[2] < 0;
    return o;
}

void roundtrip() {
    std::mt19937_64 g(12345);
    int n = 0, worst_i = -1;
    double worst = 0;
    for (int i = 0; i < 200000; ++i) {
        const bool hyp = i % 5 == 4;
        const int M = hyp ? 0 : (i % 5 == 3 ? 1 + i % 7 : 0);
        const Orbit o = make_orbit(g, hyp, M);
        if (std::fabs(cross(o.r1, o.v1)[2]) < 1e-3 * norm(cross(o.r1, o.v1))) continue;  // nearly polar: direction ambiguous
        glam::Options opt;
        opt.revolutions = M;
        opt.direction = o.retro ? glam::Direction::retrograde : glam::Direction::prograde;
        double e = 0;
        if (M == 0) {
            const auto s = glam::solve(o.r1, o.r2, o.tof, o.mu, opt);
            CHECK(s.ok(), "case %d status %d", i, (int)s.status);
            if (!s.ok()) continue;
            e = std::max(reldiff(s.v1, o.v1), reldiff(s.v2, o.v2));
        } else {
            // the constructed orbit is one of the two M-revolution solutions
            opt.branch = glam::Branch::short_period;
            const auto a = glam::solve(o.r1, o.r2, o.tof, o.mu, opt);
            opt.branch = glam::Branch::long_period;
            const auto b = glam::solve(o.r1, o.r2, o.tof, o.mu, opt);
            CHECK(a.ok() && b.ok(), "case %d M=%d statuses %d %d", i, M, (int)a.status, (int)b.status);
            if (!a.ok() || !b.ok()) continue;
            e = std::min(std::max(reldiff(a.v1, o.v1), reldiff(a.v2, o.v2)), std::max(reldiff(b.v1, o.v1), reldiff(b.v2, o.v2)));
        }
        ++n;
        if (e > worst) { worst = e; worst_i = i; }
    }
    // the constructed states carry double-precision rounding of the anomaly-to-time map, so the
    // comparison is limited by the problem's conditioning (typically 1e-15 .. 1e-12)
    CHECK(worst < 1e-8, "worst roundtrip error %.3e (case %d)", worst, worst_i);
    std::printf("  %d constructed problems, worst relative velocity difference %.2e\n", n, worst);
}

// ------------------------------------------------------------------------------------- branches
void branches() {
    std::mt19937_64 g(777);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    int tested = 0;
    for (int i = 0; i < 20000; ++i) {
        const Vec3 r1{1, 0, 0}, r2{(0.3 + 2 * U(g)) * std::cos(6 * U(g)), (0.3 + 2 * U(g)) * std::sin(6 * U(g)), 0.3 * (U(g) - 0.5)};
        const double tof = 50 * U(g) + 0.5;
        const auto all = glam::solve_all(r1, r2, tof, 1.0, 50);
        CHECK(all.status == glam::Status::ok, "solve_all status %d", (int)all.status);
        const int mmax = glam::max_revolutions(r1, r2, tof, 1.0);
        CHECK((int)all.solutions.size() == 2 * mmax + 1 || mmax > 50, "solve_all count %zu vs max_revolutions %d", all.solutions.size(), mmax);
        for (std::size_t k = 1; k + 1 < all.solutions.size(); k += 2) {
            const auto& s = all.solutions[k];
            const auto& l = all.solutions[k + 1];
            CHECK(s.branch == glam::Branch::short_period && l.branch == glam::Branch::long_period && s.revolutions == l.revolutions,
                  "ordering at %zu", k);
            CHECK(sma(r1, s.v1, 1.0) < sma(r1, l.v1, 1.0), "short-period has smaller a (M=%d)", s.revolutions);
            const auto one = glam::solve(r1, r2, tof, 1.0, {s.revolutions, glam::Branch::short_period});
            CHECK(one.ok() && reldiff(one.v1, s.v1) == 0, "solve_all equals solve");
            ++tested;
        }
        // minimum time: just above it the solution exists, just below it does not
        if (mmax >= 1) {
            const double tmin = glam::minimum_tof(r1, r2, 1.0, mmax);
            CHECK(tmin <= tof * (1 + 1e-12), "minimum_tof %.17g above a feasible tof %.17g", tmin, tof);
            CHECK(glam::solve(r1, r2, tmin * (1 + 1e-9), 1.0, {mmax}).ok(), "solution just above T_min");
            CHECK(glam::solve(r1, r2, tmin * (1 - 1e-9), 1.0, {mmax}).status == glam::Status::no_solution, "no solution just below T_min");
        }
    }
    std::printf("  %d multi-revolution solution pairs checked\n", tested);
}

// ------------------------------------------------------------------------------------- scaling
void scaling() {
    const Vec3 r1{1.0, 0.2, -0.1}, r2{-0.4, 1.3, 0.25};
    const double tof = 2.7, mu = 1.0;
    const auto base = glam::solve(r1, r2, tof, mu);
    const auto bsens = glam::sensitivities(r1, r2, tof, mu, {}, 2);
    for (double k : {1e-250, 1e-120, 1e-30, 1e30, 1e100, 1e200, 0x1p-900, 0x1p+600}) {
        // r -> k r, mu -> k^3 mu, tof unchanged  =>  v -> k v
        const Vec3 a{k * r1[0], k * r1[1], k * r1[2]}, b{k * r2[0], k * r2[1], k * r2[2]};
        const double muk = mu * k * k * k;
        if (!(muk > 0) || !std::isfinite(muk)) continue;
        const auto s = glam::solve(a, b, tof, muk);
        CHECK(s.ok(), "scale %.1e status %d", k, (int)s.status);
        if (!s.ok()) continue;
        const Vec3 e{base.v1[0] * k, base.v1[1] * k, base.v1[2] * k};
        CHECK(reldiff(s.v1, e) < 1e-14, "scale %.1e: err %.2e", k, reldiff(s.v1, e));
        const auto sn = glam::sensitivities(a, b, tof, muk, {}, 2);
        CHECK(sn.ok(), "scaled sensitivities");
        // dv/dr is scale-free, dv/dtof scales with k
        const double e1 = std::fabs(sn.jacobian[0][0] - bsens.jacobian[0][0]) / std::fabs(bsens.jacobian[0][0]);
        const double e2 = std::fabs(sn.jacobian[4][6] / k - bsens.jacobian[4][6]) / std::fabs(bsens.jacobian[4][6]);
        const double e3 = std::fabs(sn.d2(1, 0, 4) * k - bsens.d2(1, 0, 4)) / std::fabs(bsens.d2(1, 0, 4));
        CHECK(e1 < 1e-13 && e2 < 1e-13 && e3 < 1e-12, "scale %.1e: sensitivity scaling %.1e %.1e %.1e", k, e1, e2, e3);
    }
    // typical engineering units (km, km^3/s^2, s) and astronomical ones (m, m^3/s^2) agree
    const double AU = 1.495978707e8, muS = 1.32712440018e11;
    const Vec3 e1{AU, 0, 0}, m2{-1.2 * AU, 0.9 * AU, 0.05 * AU};
    const auto km = glam::solve(e1, m2, 250 * 86400.0, muS);
    const auto m = glam::solve({e1[0] * 1e3, 0, 0}, {m2[0] * 1e3, m2[1] * 1e3, m2[2] * 1e3}, 250 * 86400.0, muS * 1e9);
    CHECK(km.ok() && m.ok() && reldiff({m.v1[0] / 1e3, m.v1[1] / 1e3, m.v1[2] / 1e3}, km.v1) < 1e-14, "km vs m");
}

// Units: independent length and time scalings by exact powers of two, r -> 2^a r, t -> 2^b t,
// mu -> 2^(3a - 2b) mu, must give v -> 2^(a - b) v, over the whole double range, including
// combinations where mu itself is far outside [2^-100, 2^100] (or subnormal).
void units() {
    const Vec3 r1{1.0, 0.2, -0.1}, r2{-0.4, 1.3, 0.25};
    const double tof = 2.7, mu = 1.0;
    const auto base = glam::solve(r1, r2, tof, mu);
    glam::Options o1; o1.revolutions = 1; o1.branch = glam::Branch::short_period;
    const auto base1 = glam::solve(r1, r2, 30.0, mu, o1);
    const auto bsens = glam::sensitivities(r1, r2, tof, mu, {}, 2);
    const double bmin = glam::minimum_tof(r1, r2, mu, 1);
    int tested = 0;
    for (int a : {-900, -600, -300, -150, -40, 0, 40, 150, 300, 600, 900})
        for (int b : {-1000, -500, -200, -60, 0, 60, 200, 500, 1000}) {
            const int emu = 3 * a - 2 * b;
            if (emu < -1070 || emu > 1020) continue;  // mu itself not representable
            if (a - b < -1000 || a - b > 1000) continue;  // the answer is not representable
            const Vec3 A{std::ldexp(r1[0], a), std::ldexp(r1[1], a), std::ldexp(r1[2], a)};
            const Vec3 B{std::ldexp(r2[0], a), std::ldexp(r2[1], a), std::ldexp(r2[2], a)};
            const double muk = std::ldexp(mu, emu);
            const auto s = glam::solve(A, B, std::ldexp(tof, b), muk);
            CHECK(s.ok(), "units 2^%d, 2^%d: status %d", a, b, (int)s.status);
            if (!s.ok()) continue;
            ++tested;
            const Vec3 e{std::ldexp(base.v1[0], a - b), std::ldexp(base.v1[1], a - b), std::ldexp(base.v1[2], a - b)};
            CHECK(reldiff(s.v1, e) < 1e-14, "units 2^%d, 2^%d: err %.2e", a, b, reldiff(s.v1, e));
            const auto m1 = glam::solve(A, B, std::ldexp(30.0, b), muk, o1);
            const Vec3 e1{std::ldexp(base1.v2[0], a - b), std::ldexp(base1.v2[1], a - b), std::ldexp(base1.v2[2], a - b)};
            CHECK(m1.ok() && reldiff(m1.v2, e1) < 1e-13, "units 2^%d, 2^%d: M=1 status %d", a, b, (int)m1.status);
            const double tm = glam::minimum_tof(A, B, muk, 1);
            CHECK(std::fabs(std::ldexp(tm, -b) / bmin - 1) < 1e-14, "units 2^%d, 2^%d: minimum_tof", a, b);
            const auto sn = glam::sensitivities(A, B, std::ldexp(tof, b), muk, {}, 2);
            // scale exponents: dv/dr 2^-b, dv/dtof 2^(a - 2b), d2v/dr dr 2^(-a - b), d2v/dtof2 2^(a - 3b),
            // d2v/dr dtof 2^-2b. Where one exceeds the double range the result must be invalid_input.
            const int ex[5] = {-b, a - 2 * b, -a - b, a - 3 * b, -2 * b};
            bool over = false;
            for (int xe : ex) over |= xe > 1015;
            if (over) {
                CHECK(sn.status == glam::Status::invalid_input, "units 2^%d, 2^%d: derivative overflow status %d", a, b,
                      (int)sn.status);
                continue;
            }
            CHECK(sn.ok(), "units 2^%d, 2^%d: sensitivities status %d", a, b, (int)sn.status);
            if (!sn.ok()) continue;
            auto rel = [](double got, int xe, double want) {  // skip values that underflow (|xe| beyond range)
                return xe < -1015 ? 0.0 : std::fabs(std::ldexp(got, -xe) / want - 1);
            };
            const double e1s = rel(sn.jacobian[0][0], ex[0], bsens.jacobian[0][0]);
            const double e2s = rel(sn.jacobian[4][6], ex[1], bsens.jacobian[4][6]);
            const double e3s = rel(sn.d2(1, 0, 4), ex[2], bsens.d2(1, 0, 4));
            const double e4s = rel(sn.d2(2, 6, 6), ex[3], bsens.d2(2, 6, 6));
            const double e5s = rel(sn.d2(3, 1, 6), ex[4], bsens.d2(3, 1, 6));
            CHECK(e1s < 1e-13 && e2s < 1e-13 && e3s < 1e-12 && e4s < 1e-12 && e5s < 1e-12,
                  "units 2^%d, 2^%d: sensitivity scaling %.1e %.1e %.1e %.1e %.1e", a, b, e1s, e2s, e3s, e4s, e5s);
        }
    std::printf("  %d unit combinations checked\n", tested);
    // decimal units far from 1: light-years and seconds, millimetres and years
    const double ly = 9.4607e15, muS = 1.32712440018e20;  // m^3/s^2
    const auto big = glam::solve({ly, 0, 0}, {0.3 * ly, 0.8 * ly, 0}, 3e13, muS * 1e10);
    CHECK(big.ok(), "light-year scale status %d", (int)big.status);
    // subnormal mu
    const auto sub = glam::solve(r1, r2, std::ldexp(tof, 530), std::ldexp(1.0, -1060));
    CHECK(sub.ok(), "subnormal mu status %d", (int)sub.status);
    if (sub.ok()) {
        const Vec3 e{std::ldexp(base.v1[0], -530), std::ldexp(base.v1[1], -530), std::ldexp(base.v1[2], -530)};
        CHECK(reldiff(sub.v1, e) < 1e-14, "subnormal mu err %.2e", reldiff(sub.v1, e));
    }
    // answers that cannot be represented are reported, not returned as inf or 0
    using S = glam::Status;
    CHECK(glam::solve({1e300, 0, 0}, {0, 1e300, 0}, 1e-300, 1.0).status == S::invalid_input, "unrepresentable (T underflows)");
    CHECK(glam::solve({1e-300, 0, 0}, {0, 1e-300, 0}, 1e300, 1.0).status == S::invalid_input, "unrepresentable (T overflows)");
}

// Reference normal: replaces +z as the direction axis, and defines the plane for antipodal endpoints.
void plane() {
    using S = glam::Status;
    const Vec3 r1{1, 0, 0}, ap{-2, 0, 0};
    glam::Options oz; oz.plane_normal = {0, 0, 1};
    CHECK(glam::solve(r1, ap, 3.0, 1.0).status == S::degenerate_geometry, "antipodal without normal");
    const auto a = glam::solve(r1, ap, 3.0, 1.0, oz);
    CHECK(a.ok(), "antipodal with normal: status %d", (int)a.status);
    // the limit of nearly antipodal transfers in the same plane and direction
    const auto near = glam::solve(r1, {-2, 2e-9, 0}, 3.0, 1.0);
    CHECK(near.ok() && reldiff(a.v1, near.v1) < 1e-8 && reldiff(a.v2, near.v2) < 1e-8,
          "antipodal vs limit: %.2e %.2e", reldiff(a.v1, near.v1), reldiff(a.v2, near.v2));
    CHECK(a.v1[2] == 0 && a.v2[2] == 0, "velocities in the plane");
    CHECK(a.v1[1] > 0, "prograde about the normal");
    // the normal's magnitude does not matter; a non-perpendicular normal is projected
    glam::Options o5; o5.plane_normal = {0, 0, 5e200};
    const auto a5 = glam::solve(r1, ap, 3.0, 1.0, o5);
    CHECK(a5.ok() && a5.v1 == a.v1 && a5.v2 == a.v2, "normal magnitude");
    glam::Options ot; ot.plane_normal = {0.7, 0, 1};
    const auto at = glam::solve(r1, ap, 3.0, 1.0, ot);
    CHECK(at.ok() && reldiff(at.v1, a.v1) < 1e-15, "projected normal %.2e", reldiff(at.v1, a.v1));
    // retrograde about n == prograde about -n
    glam::Options orz = oz; orz.direction = glam::Direction::retrograde;
    glam::Options omz; omz.plane_normal = {0, 0, -1};
    const auto b1 = glam::solve(r1, ap, 3.0, 1.0, orz), b2 = glam::solve(r1, ap, 3.0, 1.0, omz);
    CHECK(b1.ok() && b2.ok() && b1.v1 == b2.v1 && b1.v1[1] < 0, "retrograde about n");
    // another plane: normal +y. Motion counter-clockwise about +y goes from +x towards -z.
    glam::Options oy; oy.plane_normal = {0, 1, 0};
    const auto c = glam::solve(r1, ap, 3.0, 1.0, oy);
    CHECK(c.ok() && c.v1[1] == 0 && c.v1[2] < 0 && std::fabs(c.v1[2] + a.v1[1]) < 1e-15, "plane about +y");
    // normal parallel to r1: still undefined
    glam::Options ox; ox.plane_normal = {3, 0, 0};
    CHECK(glam::solve(r1, ap, 3.0, 1.0, ox).status == S::degenerate_geometry, "normal parallel to r1");
    // same-ray endpoints stay degenerate
    CHECK(glam::solve(r1, {3, 0, 0}, 3.0, 1.0, oz).status == S::degenerate_geometry, "0 deg with normal");
    // antipodal to within rounding, in a general direction
    const Vec3 g1{0.3, -0.8, 0.52}, g2{-0.3 * 1.7, 0.8 * 1.7, -0.52 * 1.7};
    glam::Options og; og.plane_normal = {0.8, 0.3, 0};
    const auto ga = glam::solve(g1, g2, 4.0, 1.0, og);
    CHECK(ga.ok(), "general antipodal status %d", (int)ga.status);
    if (ga.ok()) {
        // the normal is perpendicular to g1 already, so it is the plane normal
        const Vec3 n{0.8, 0.3, 0};
        const double vn = (ga.v1[0] * n[0] + ga.v1[1] * n[1] + ga.v1[2] * n[2]) /
                          std::sqrt(ga.v1[0] * ga.v1[0] + ga.v1[1] * ga.v1[1] + ga.v1[2] * ga.v1[2]);
        CHECK(std::fabs(vn) < 1e-15, "general antipodal: velocity out of plane %.1e", vn);
    }
    // multiple revolutions and solve_all with antipodal endpoints
    glam::Options om = oz; om.revolutions = 1;
    CHECK(glam::solve(r1, ap, 40.0, 1.0, om).ok(), "antipodal M = 1");
    const auto all = glam::solve_all(r1, ap, 40.0, 1.0, 5, glam::Direction::prograde, {0, 0, 1});
    CHECK(all.status == S::ok && all.solutions.size() >= 3, "antipodal solve_all");
    CHECK(glam::max_revolutions(r1, ap, 40.0, 1.0, glam::Direction::prograde, {0, 0, 1}) >= 1, "antipodal max_revolutions");
    CHECK(std::isfinite(glam::minimum_tof(r1, ap, 1.0, 1, glam::Direction::prograde, {0, 0, 1})), "antipodal minimum_tof");
    // derivatives do not exist at antipodal endpoints
    CHECK(glam::sensitivities(r1, ap, 3.0, 1.0, oz, 1).status == S::degenerate_geometry, "antipodal sensitivities");
    // non-degenerate geometry: normal +z gives the same bits as no normal; -z flips the direction
    const Vec3 q1{1.0, 0.2, -0.1}, q2{-0.4, 1.3, 0.25};
    const auto d0 = glam::solve(q1, q2, 2.7, 1.0), dz = glam::solve(q1, q2, 2.7, 1.0, oz);
    // The tables leave problems with a normal to the kernel, so with them the two agree to rounding only.
    const auto same = [](const Vec3& a, const Vec3& b) {
        const double tol = glam::uses_tables() ? 1e-14 : 0.0;
        return std::fabs(a[0] - b[0]) <= tol && std::fabs(a[1] - b[1]) <= tol && std::fabs(a[2] - b[2]) <= tol;
    };
    CHECK(dz.ok() && same(d0.v1, dz.v1) && same(d0.v2, dz.v2), "normal +z == default");
    glam::Options rd; rd.direction = glam::Direction::retrograde;
    const auto dr = glam::solve(q1, q2, 2.7, 1.0, rd), dm = glam::solve(q1, q2, 2.7, 1.0, omz);
    CHECK(dr.ok() && dm.ok() && same(dr.v1, dm.v1), "normal -z == retrograde");
    // polar transfer (h_z = 0): the normal decides the direction
    glam::Options on; on.plane_normal = {0, -1, 0};
    const auto p1 = glam::solve({1, 0, 0}, {0, 0, 1}, 1.0, 1.0, on);
    CHECK(p1.ok() && p1.v1[2] > 0, "polar transfer, short way about -y");
    glam::Options op; op.plane_normal = {0, 1, 0};
    const auto p2 = glam::solve({1, 0, 0}, {0, 0, 1}, 1.0, 1.0, op);
    CHECK(p2.ok() && p2.v1[2] < 0, "polar transfer, long way about +y");
    // invalid normal
    glam::Options obad; obad.plane_normal = {NAN, 0, 1};
    CHECK(glam::solve(r1, ap, 3.0, 1.0, obad).status == S::invalid_input, "NaN normal");
}

// ------------------------------------------------------------------------------------- sensitivities
void sensitivities() {
    std::mt19937_64 g(4242);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double worst1 = 0, worst2 = 0;
    for (int i = 0; i < 400; ++i) {
        const Vec3 r1{1.0 + 0.2 * U(g), 0.1 * U(g), 0.1 * (U(g) - 0.5)};
        const double ang = 0.3 + 5.5 * U(g), R = 0.5 + 2 * U(g);
        const Vec3 r2{R * std::cos(ang), R * std::sin(ang), 0.3 * (U(g) - 0.5)};
        const int M = i % 4 == 3 ? 1 + i % 3 : 0;
        const double tof = M ? (M + 1) * 2 * glam::kPi * (1.0 + U(g)) : 0.5 + 4 * U(g);
        glam::Options o;
        o.revolutions = M;
        o.branch = i % 2 ? glam::Branch::short_period : glam::Branch::long_period;
        const auto s = glam::sensitivities(r1, r2, tof, 1.0, o, 2);
        if (s.status == glam::Status::no_solution) continue;
        CHECK(s.ok(), "case %d status %d", i, (int)s.status);
        if (!s.ok()) continue;
        // central differences on y = (r1, r2, tof), step relative to the variable's scale
        for (int k = 0; k < 7; ++k) {
            Vec3 a = r1, b = r2;
            double t = tof;
            const double h = 1e-6 * (k < 6 ? 1.0 : tof);
            auto shifted = [&](double d) {
                Vec3 aa = a, bb = b;
                double tt = t;
                if (k < 3) aa[k] += d; else if (k < 6) bb[k - 3] += d; else tt += d;
                return glam::sensitivities(aa, bb, tt, 1.0, o, 1);
            };
            const auto p = shifted(h), m = shifted(-h);
            CHECK(p.ok() && m.ok(), "fd status");
            for (int j = 0; j < 6; ++j) {
                const double zp = j < 3 ? p.v1[j] : p.v2[j - 3], zm = j < 3 ? m.v1[j] : m.v2[j - 3];
                const double fd = (zp - zm) / (2 * h);
                const double scale = 1.0 + std::fabs(s.jacobian[j][k]);
                worst1 = std::max(worst1, std::fabs(fd - s.jacobian[j][k]) / scale);
                for (int q = 0; q < 7; ++q) {
                    const double fd2 = (p.jacobian[j][q] - m.jacobian[j][q]) / (2 * h);
                    const double sc2 = 1.0 + std::fabs(s.d2(j, q, k));
                    worst2 = std::max(worst2, std::fabs(fd2 - s.d2(j, q, k)) / sc2);
                }
            }
        }
        // order 1 and order 2 agree on the first derivatives
        const auto s1 = glam::sensitivities(r1, r2, tof, 1.0, o, 1);
        for (int j = 0; j < 6; ++j)
            for (int k = 0; k < 7; ++k)
                CHECK(std::fabs(s1.jacobian[j][k] - s.jacobian[j][k]) <= 1e-12 * (1 + std::fabs(s.jacobian[j][k])), "order 1 vs 2");
    }
    // mu derivatives from the scaling identity, against central differences in mu
    {
        const Vec3 r1{7000, 300, -200}, r2{-3000, 8000, 1500};
        const double mu = 398600.4418, t = 5000.0, h = mu * 1e-6;
        const auto s = glam::sensitivities(r1, r2, t, mu, {}, 2);
        const auto m = glam::mu_sensitivities(s, t, mu);
        const auto p = glam::solve(r1, r2, t, mu + h), q = glam::solve(r1, r2, t, mu - h);
        double e = 0, sc = 0;
        for (int j = 0; j < 3; ++j) {
            e = std::max(e, std::fabs((p.v1[j] - q.v1[j]) / (2 * h) - m.dz_dmu[j]));
            sc = std::max(sc, std::fabs(m.dz_dmu[j]));
        }
        CHECK(e < 1e-8 * sc, "dz/dmu vs central differences: %.2e", e / sc);
    }
    // finite differences carry O(h^2) truncation and O(eps/h) rounding: ~1e-9 at best
    CHECK(worst1 < 1e-6, "first-order vs central differences: %.2e", worst1);
    CHECK(worst2 < 1e-5, "second-order vs central differences of the Jacobian: %.2e", worst2);
    std::printf("  worst deviation from central differences: J %.2e, H %.2e (finite-difference limited)\n", worst1, worst2);
}

// ------------------------------------------------------------------------------------- threads
// The solver is reentrant: many threads solving concurrently give bit-identical results to a
// serial run (run this suite under -fsanitize=thread in CI).
void threads() {
    const int n = 20000;
    std::mt19937_64 g(99);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<double> r1(3 * n), r2(3 * n), tof(n), v1(3 * n), v2(3 * n);
    for (int i = 0; i < n; ++i) {
        r1[3 * i] = 1; r1[3 * i + 1] = 0.1 * U(g); r1[3 * i + 2] = 0;
        const double a = 0.2 + 5.8 * U(g), R = 0.3 + 3 * U(g);
        r2[3 * i] = R * std::cos(a); r2[3 * i + 1] = R * std::sin(a); r2[3 * i + 2] = 0.2 * (U(g) - 0.5);
        tof[i] = 0.1 + 20 * U(g);
    }
    glam::Options o;
    for (int i = 0; i < n; ++i) glam::solve(&r1[3 * i], &r2[3 * i], tof[i], 1.0, o, &v1[3 * i], &v2[3 * i]);
    std::atomic<int> mismatches{0};
    std::vector<std::thread> th;
    for (int t = 0; t < 8; ++t)
        th.emplace_back([&, t] {
            for (int rep = 0; rep < 2; ++rep)
                for (int i = t; i < n; i += 3) {
                    double a[3], b[3];
                    glam::solve(&r1[3 * i], &r2[3 * i], tof[i], 1.0, o, a, b);
                    if (std::memcmp(a, &v1[3 * i], 24) || std::memcmp(b, &v2[3 * i], 24)) ++mismatches;
                    glam::Options om; om.revolutions = 1;
                    double c[3], d[3];
                    glam::solve(&r1[3 * i], &r2[3 * i], tof[i] + 10, 1.0, om, c, d);
                    double J[42];
                    (void)glam::sensitivities(&r1[3 * i], &r2[3 * i], tof[i], 1.0, o, 1, c, d, J, nullptr);
                }
        });
    for (auto& x : th) x.join();
    CHECK(mismatches == 0, "%d results differ between threads and the serial run", mismatches.load());
    // the batch API gives the same bits
    std::vector<double> w1(3 * n), w2(3 * n);
    std::vector<glam::Status> st(n);
    const std::size_t solved = glam::solve_batch(n, r1.data(), r2.data(), tof.data(), 1.0, o, w1.data(), w2.data(), st.data(), 8);
    CHECK(solved == (std::size_t)n, "batch solved %zu of %d", solved, n);
    CHECK(std::memcmp(w1.data(), v1.data(), 24 * n) == 0 && std::memcmp(w2.data(), v2.data(), 24 * n) == 0, "batch bits");
}

// ------------------------------------------------------------------------------------- near minimum
// Next to the minimum time of flight the two M-revolution solutions merge: existence must be decided for
// the exact inputs, and the velocities must keep full precision (plain double arithmetic gives ~1e-8).
void near_minimum(const std::string& dir) {
    std::ifstream f(dir + "/near_minimum.csv");
    CHECK(f.good(), "cannot open near_minimum.csv in %s", dir.c_str());
    std::string line;
    int n = 0, none = 0;
    double worst = 0;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<double> v;
        std::stringstream ss(line);
        for (std::string cell; std::getline(ss, cell, ',');) v.push_back(std::strtod(cell.c_str(), nullptr));
        CHECK(v.size() == 21, "row with %zu columns", v.size());
        if (v.size() != 21) continue;
        ++n;
        const Vec3 r1{v[0], v[1], v[2]}, r2{v[3], v[4], v[5]};
        const int M = (int)v[7];
        const bool exists = v[8] != 0;
        none += !exists;
        CHECK((glam::max_revolutions(r1, r2, v[6], 1.0) >= M) == exists, "max_revolutions, M = %d", M);
        for (int b = 0; b < 2; ++b) {
            const auto s = glam::solve(r1, r2, v[6], 1.0, {M, b ? glam::Branch::long_period : glam::Branch::short_period});
            CHECK(s.status == (exists ? glam::Status::ok : glam::Status::no_solution), "%s", glam::to_string(s.status));
            if (!s.ok() || !exists) continue;
            const double* q = &v[9 + 6 * (std::size_t)b];
            worst = std::max({worst, reldiff(s.v1, {q[0], q[1], q[2]}), reldiff(s.v2, {q[3], q[4], q[5]})});
        }
    }
    CHECK(n >= 50 && none >= 5, "%d rows, %d without solution", n, none);
    CHECK(worst < 1e-11, "worst error %.2e", worst);

    // Nearly coincident endpoints as well: the inputs decide the answer less precisely there, so the
    // bound is the error estimate of each problem.
    std::ifstream f2(dir + "/near_minimum_coincident.csv");
    CHECK(f2.good(), "cannot open near_minimum_coincident.csv in %s", dir.c_str());
    n = 0;
    while (std::getline(f2, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<double> v;
        std::stringstream ss(line);
        for (std::string cell; std::getline(ss, cell, ',');) v.push_back(std::strtod(cell.c_str(), nullptr));
        CHECK(v.size() == 21, "row with %zu columns", v.size());
        if (v.size() != 21) continue;
        ++n;
        const Vec3 r1{v[0], v[1], v[2]}, r2{v[3], v[4], v[5]};
        for (int b = 0; b < 2; ++b) {
            const glam::Options o{(int)v[7], b ? glam::Branch::long_period : glam::Branch::short_period};
            const auto s = glam::solve(r1, r2, v[6], 1.0, o);
            CHECK(s.ok(), "row %d: %s", n, glam::to_string(s.status));
            if (!s.ok()) continue;
            const double* q = &v[9 + 6 * (std::size_t)b];
            const double e = std::max(reldiff(s.v1, {q[0], q[1], q[2]}), reldiff(s.v2, {q[3], q[4], q[5]}));
            const double est = glam::error_estimate(r1, r2, v[6], 1.0, o);
            CHECK(e <= est, "row %d, branch %d: error %.2e, estimate %.2e", n, b, e, est);
        }
    }
    CHECK(n >= 30, "%d rows", n);
}

// Flights so short that gravity does not matter: a straight line, or for the long way in to the centre and
// out again. Down to the smallest time accepted.
void short_flights() {
    const Vec3 r1{1.1329997691200582, -0.26390240474572463, 1.7811854551030004}, r2{2.2337125972253875, -2.7475190712929605, -2.101223432459227};
    const double R1 = norm(r1), R2 = norm(r2);
    for (int e = -12; e >= -95; --e)
        for (int d = 0; d < 2; ++d) {
            const double t = std::pow(10.0, e);
            glam::Options o;
            o.direction = d ? glam::Direction::retrograde : glam::Direction::prograde;
            const auto s = glam::solve(r1, r2, t, 1.0, o);
            CHECK(s.ok(), "1e%d: %s", e, glam::to_string(s.status));
            Vec3 w;
            for (std::size_t i = 0; i < 3; ++i) w[i] = (d ? r2[i] - r1[i] : -r1[i] / R1 * (R1 + R2)) / t;
            CHECK(reldiff(s.v1, w) < 2e-14, "tof 1e%d, direction %d: %.2e", e, d, reldiff(s.v1, w));
        }
}

// ------------------------------------------------------------------------------------- batch
// Every status and every bit of a batch equals the single calls, whatever the inputs: ordinary problems
// mixed with invalid, degenerate, extreme and unsolvable ones, all options, any batch size and threads.
void batch() {
    std::mt19937_64 g(20261227);
    std::uniform_real_distribution<double> U(0, 1);
    const double nan = std::nan(""), inf = INFINITY;
    long bad[5] = {0, 0, 0, 0, 0};
    for (int round = 0; round < 60; ++round) {
        const std::size_t n = round < 20 ? (std::size_t)round : 3000;
        std::vector<double> r1(3 * n), r2(3 * n), tof(n), v1(3 * n, 7.0), v2(3 * n, 7.0);
        for (std::size_t i = 0; i < n; ++i) {
            const double scale = U(g) < 0.1 ? std::pow(10.0, 300 * (2 * U(g) - 1)) : 1.0;
            for (std::size_t k = 0; k < 3; ++k) { r1[3 * i + k] = scale * (2 * U(g) - 1); r2[3 * i + k] = scale * (2 * U(g) - 1); }
            tof[i] = std::pow(10.0, 4 * U(g) - 2);
            const double kind = U(g);
            if (kind < 0.02) r1[3 * i + (std::size_t)(3 * U(g))] = nan;
            else if (kind < 0.04) r2[3 * i] = inf;
            else if (kind < 0.06) tof[i] = U(g) < 0.5 ? -tof[i] : (U(g) < 0.5 ? 0.0 : nan);
            else if (kind < 0.08) tof[i] = U(g) < 0.5 ? inf : 1e-310;
            else if (kind < 0.12) for (std::size_t k = 0; k < 3; ++k) r2[3 * i + k] = (U(g) < 0.5 ? -2.0 : 2.0) * r1[3 * i + k];
            else if (kind < 0.14) for (std::size_t k = 0; k < 3; ++k) r1[3 * i + k] = 0;
            else if (kind < 0.20) for (std::size_t k = 0; k < 3; ++k) r2[3 * i + k] = r1[3 * i + k] * (1 + 1e-6 * U(g));
            else if (kind < 0.24) tof[i] = std::pow(10.0, 200 * (2 * U(g) - 1));
        }
        glam::Options o;
        o.revolutions = round % 4 == 3 ? 5 : round % 4;
        o.branch = round & 4 ? glam::Branch::short_period : glam::Branch::long_period;
        o.direction = round & 8 ? glam::Direction::retrograde : glam::Direction::prograde;
        if (round % 5 == 4) o.plane_normal = {0.3, -0.4, 0.7};
        if (round == 57) o.plane_normal = {nan, 0, 0};
        if (round == 58) o.revolutions = -1;
        const double mu = round == 55 ? nan : round == 56 ? -1.0 : round % 7 == 6 ? 3.986e14 : 1.0;
        std::vector<glam::Status> st(n);
        const std::size_t solved = glam::solve_batch(n, r1.data(), r2.data(), tof.data(), mu, o, v1.data(), v2.data(), st.data(), 1 + round % 3);
        std::size_t ok = 0, differ = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double a[3] = {7, 7, 7}, b[3] = {7, 7, 7};  // untouched unless solved
            const glam::Status s = glam::solve(&r1[3 * i], &r2[3 * i], tof[i], mu, o, a, b);
            ok += s == glam::Status::ok;
            ++bad[(int)s];
            if (s != st[i] || std::memcmp(a, &v1[3 * i], 24) || std::memcmp(b, &v2[3 * i], 24)) {
                double rel = 0;
                for (std::size_t k = 0; k < 3; ++k)
                    rel = std::max({rel, std::fabs(a[k] - v1[3 * i + k]) / std::fabs(a[k]), std::fabs(b[k] - v2[3 * i + k]) / std::fabs(b[k])});
                if (++differ <= 3) std::printf("  round %d, problem %zu: status %d alone, %d in the batch (%d threads), largest relative difference %.2e\n", round, i, (int)s, (int)st[i], 1 + round % 3, rel);
            }
            if (s == glam::Status::ok) for (int k = 0; k < 3; ++k) if (!std::isfinite(a[k]) || !std::isfinite(b[k])) ++differ;
        }
        CHECK(differ == 0, "round %d: %zu of %zu problems differ", round, differ, n);
        CHECK(ok == solved, "round %d: returned %zu, solved %zu", round, solved, ok);
    }
    CHECK(bad[0] > 1000 && bad[1] > 1000 && bad[2] > 1000 && bad[3] > 500, "statuses %ld %ld %ld %ld", bad[0], bad[1], bad[2], bad[3]);
    CHECK(bad[4] == 0, "%ld not converged", bad[4]);
}

// ------------------------------------------------------------------------------------- sens_extreme
// Derivatives near 0 and 180 degrees with radii of very different size, and short chords, against 160-digit
// differences (validation/sens_extreme.py). Block by block: (v1, v2) by (r1, r2, tof).
void sens_extreme(const std::string& dir) {
    std::ifstream f(dir + "/sens_extreme.csv");
    std::string line;
    int n = 0;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::stringstream ss(line);
        std::string family, c;
        std::getline(ss, family, ',');
        double a[58];
        int k = 0;
        while (k < 58 && std::getline(ss, c, ',')) a[k++] = std::strtod(c.c_str(), nullptr);
        CHECK(k == 58, "bad line in sens_extreme.csv");
        if (k != 58) return;
        const double *y = a + 3, *v = a + 10, *J = a + 16;
        const Vec3 r1{y[0], y[1], y[2]}, r2{y[3], y[4], y[5]};
        glam::Options o;
        o.revolutions = (int)a[1];
        o.branch = a[2] < 0 ? glam::Branch::short_period : glam::Branch::long_period;
        for (int order = 1; order <= 2; ++order) {
            const auto s = glam::sensitivities(r1, r2, y[6], 1.0, o, order);
            CHECK(s.ok(), "%s %g status %d", family.c_str(), a[0], (int)s.status);
            const double ev = std::max(reldiff(s.v1, {v[0], v[1], v[2]}), reldiff(s.v2, {v[3], v[4], v[5]}));
            const double est = glam::error_estimate(r1.data(), r2.data(), y[6], s.v1.data(), s.v2.data(), &s.jacobian[0][0]);
            CHECK(ev <= est, "%s %g velocity error %.2e above estimate %.2e", family.c_str(), a[0], ev, est);
            for (int b = 0; b < 6; ++b) {
                double d = 0, z = 0;
                for (int j = b / 3 * 3; j < b / 3 * 3 + 3; ++j)
                    for (int i = b % 3 * 3; i < std::min(7, b % 3 * 3 + 3); ++i) {
                        const double q = J[7 * j + i], e = s.jacobian[(std::size_t)j][(std::size_t)i] - q;
                        d += e * e; z += q * q;
                    }
                CHECK(std::sqrt(d) <= 2e-13 * std::sqrt(z), "%s %g M=%d block %d error %.2e", family.c_str(), a[0], o.revolutions, b, std::sqrt(d / z));
            }
        }
        ++n;
    }
    CHECK(n >= 45, "only %d cases in sens_extreme.csv", n);
}

// ------------------------------------------------------------------------------------- sens_attack
// First and second derivatives where an optimiser could be misled: next to the minimum time, at 0, 180 and 360 degrees, short
// chords, the parabola, flights up to 1e22 long, both sides of the table boundaries (validation/attack_derivatives.py).
// J block by block; H weighted with the size of the steps. Every row carries its tolerance: 100 times the conditioning, at least 1e-12.
void sens_attack(const std::string& dir) {
    std::ifstream f(dir + "/sens_attack.csv");
    std::string line;
    int n = 0;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<double> a;
        std::stringstream ss(line);
        for (std::string c; std::getline(ss, c, ',');) a.push_back(std::strtod(c.c_str(), nullptr));
        CHECK(a.size() == 228, "row with %zu columns", a.size());
        if (a.size() != 228) return;
        ++n;
        const double *y = &a[5], *J = &a[18], *H = &a[60];
        const Vec3 r1{y[0], y[1], y[2]}, r2{y[3], y[4], y[5]};
        const double chord = norm({r2[0] - r1[0], r2[1] - r1[1], r2[2] - r1[2]});
        const double L1 = std::min(norm(r1), chord), L2 = std::min(norm(r2), chord), L[7] = {L1, L1, L1, L2, L2, L2, y[6]};
        const auto s = glam::sensitivities(r1, r2, y[6], 1.0, {(int)a[1], a[2] < 0 ? glam::Branch::short_period : glam::Branch::long_period}, 2);
        CHECK(s.ok(), "row %d: %s", n, glam::to_string(s.status));
        if (!s.ok()) continue;
        double d[2][3] = {}, z[2][3] = {}, dH[2] = {}, zH[2] = {};
        for (int j = 0, q = 0; j < 6; ++j)
            for (int i = 0; i < 7; ++i) {
                const double w = J[7 * j + i], e = s.jacobian[(std::size_t)j][(std::size_t)i] - w;
                d[j / 3][i / 3] += e * e; z[j / 3][i / 3] += w * w;
                for (int k = i; k < 7; ++k, ++q)
                    for (int swap = 0; swap < (k > i ? 2 : 1); ++swap) {
                        const double h = H[q] * L[i] * L[k], g = s.hessian[(std::size_t)((7 * j + (swap ? k : i)) * 7 + (swap ? i : k))] * L[i] * L[k] - h;
                        dH[j / 3] += g * g; zH[j / 3] += h * h;
                    }
            }
        for (int o = 0; o < 2; ++o) {
            for (int b = 0; b < 3; ++b)
                CHECK(std::sqrt(d[o][b]) <= a[3] * std::sqrt(z[o][b]), "row %d, family %g, M=%g, J of v%d by input %d: error %.2e, allowed %.2e", n, a[0], a[1], o + 1, b, std::sqrt(d[o][b] / z[o][b]), a[3]);
            CHECK(std::sqrt(dH[o]) <= a[4] * std::sqrt(zH[o]), "row %d, family %g, M=%g, H of v%d: error %.2e, allowed %.2e", n, a[0], a[1], o + 1, std::sqrt(dH[o] / zH[o]), a[4]);
        }
    }
    CHECK(n >= 50, "%d rows", n);
}

// ------------------------------------------------------------------------------------- table_edges
// Problems on both sides of every boundary of the solution tables, one unit in the last place apart, and further outside, against
// 50-digit solutions (validation/table_edges.py). The error must stay below its estimate; one call and a batch give the same bits.
void table_edges(const std::string& dir) {
    std::ifstream f(dir + "/table_edges.csv");
    std::string line;
    int n = 0, minimum = 0;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> c;
        std::stringstream ss(line);
        for (std::string x; std::getline(ss, x, ',');) c.push_back(x);
        CHECK(c.size() >= 17, "row with %zu columns", c.size());
        if (c.size() < 17) return;
        ++n;
        std::vector<double> a;
        for (std::size_t i = 2; i < c.size(); ++i) a.push_back(std::strtod(c[i].c_str(), nullptr));
        const int M = (int)a[0];
        const bool tmin = c[0] == "tmin";
        minimum += tmin;
        const Vec3 r1{a[2], a[3], a[4]}, r2{a[5], a[6], a[7]};
        CHECK(a.size() == (M ? 21u : 15u), "row %d with %zu numbers", n, a.size());
        if (a.size() != (M ? 21u : 15u)) return;
        for (int b = 0; b < (M ? 2 : 1); ++b) {
            const glam::Options o{M, M && !b ? glam::Branch::short_period : glam::Branch::long_period};
            const auto s = glam::solve(r1, r2, a[8], 1.0, o);
            CHECK(s.ok(), "row %d (%s %s, M=%d): %s", n, c[0].c_str(), c[1].c_str(), M, glam::to_string(s.status));
            if (!s.ok()) continue;
            const double* q = &a[9 + 6 * (std::size_t)b];
            const double e = std::max(reldiff(s.v1, {q[0], q[1], q[2]}), reldiff(s.v2, {q[3], q[4], q[5]})), est = glam::error_estimate(r1, r2, a[8], 1.0, o);
            CHECK(e <= est, "row %d (%s %s, M=%d, branch %d): error %.2e, estimate %.2e", n, c[0].c_str(), c[1].c_str(), M, b, e, est);
            CHECK(e < (tmin ? 1e-10 : 1e-11), "row %d (%s %s, M=%d, branch %d): error %.2e", n, c[0].c_str(), c[1].c_str(), M, b, e);
            double R1[24], R2[24], t[8], v1[24], v2[24];
            glam::Status st[8];
            for (int i = 0; i < 24; ++i) { R1[i] = r1[(std::size_t)i % 3]; R2[i] = r2[(std::size_t)i % 3]; t[i / 3] = a[8]; }
            CHECK(glam::solve_batch(8, R1, R2, t, 1.0, o, v1, v2, st) == 8, "row %d: batch", n);
            CHECK(!std::memcmp(v1 + 9, s.v1.data(), 24) && !std::memcmp(v2 + 9, s.v2.data(), 24), "row %d: a batch gives other bits", n);
        }
    }
    CHECK(n >= 250 && minimum >= 30, "%d rows, %d near the minimum", n, minimum);
}

// ------------------------------------------------------------------------------------- backup
// The safeguarded solver, called directly, for nearly coincident endpoints: velocities against those of the root
// polished with a double-double residual. Every error must be below its estimate.
void backup() {
    std::mt19937_64 g(17);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G;
    int n = 0, above = 0;
    double worst = 0;
    for (int i = 0; i < 60000; ++i) {
        const double chord = std::pow(10.0, -4.5 + 4.5 * U(g));
        Vec3 a{G(g), G(g), G(g)}, b{G(g), G(g), G(g)};
        const double na = norm(a), nb = norm(b);
        for (std::size_t j = 0; j < 3; ++j) { a[j] /= na; b[j] = a[j] + chord * b[j] / nb; }
        const int M = i % 3 == 0 ? 0 : U(g) < 0.5 ? 1 : (int)std::pow(10.0, 3 * U(g));
        const double T = M ? M * glam::kPi * (1 + std::pow(10.0, -4 + 5 * U(g))) : std::pow(10.0, -1.5 + 3 * U(g));
        glam::Geom q;
        if (!glam::make_geom(a.data(), b.data(), 1.0, 1.0, false, q)) continue;
        const double tof = T / q.T;
        if (!glam::make_geom(a.data(), b.data(), tof, 1.0, false, q)) continue;
        double x[2];
        if (M == 0 ? glam::solve0_x(q, x[0]) < 0 : glam::solveM_x(q, M, x[0], x[1]) != 2) continue;
        glam::LamCtx k{q.lambda, q.l2, q.l3, q.sig2};
        k.Mpi = M * glam::kPi;
        const glam::dd::Problem p(a.data(), b.data(), tof, 1.0, q.lambda, M);
        for (int s = 0; s < (M ? 2 : 1); ++s) {
            if (std::fabs(x[s]) >= 1) continue;  // the double-double formula is for ellipses
            double xr = x[s];
            for (int it = 0; it < 4; ++it) xr -= (p.tof(xr) - p.T).h / glam::tof_derivs(q, k, xr).DT;
            Vec3 v1, v2, w1, w2;
            glam::velocities(q, x[s], v1.data(), v2.data());
            glam::velocities(q, xr, w1.data(), w2.data());
            const double e = std::max(reldiff(v1, w1), reldiff(v2, w2));
            const double r = e / glam::error_estimate(a, b, tof, 1.0, {M, s ? glam::Branch::long_period : glam::Branch::short_period});
            above += !(r <= 1);
            worst = std::max(worst, r);
            ++n;
        }
    }
    CHECK(n > 50000 && above == 0, "%d of %d above the estimate, worst %.2f of it", above, n, worst);
}

// ------------------------------------------------------------------------------------- same_bits
// solve_all gives the bits of solve in any units, at any ratio of the radii and with a reference normal of any size.
void same_bits() {
    std::mt19937_64 g(23);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G;
    int n = 0, differ = 0;
    for (int i = 0; i < 40000; ++i) {
        const double ra = i % 4 == 1 ? std::pow(2.0, 220 * U(g) - 110) : 1.0;
        const double rb = ra * std::pow(10.0, i % 4 == 0 ? 15 + 16 * U(g) : 2 * U(g) - 1);
        const double mu = i % 4 == 2 ? std::pow(2.0, 600 * U(g) - 300) : 1.0, qn = i % 4 == 3 ? std::pow(2.0, 260 * U(g) - 130) : 0.0;
        const Vec3 a{ra * G(g), ra * G(g), ra * G(g)}, b{rb * G(g), rb * G(g), rb * G(g)}, w{qn * G(g), qn * G(g), qn * G(g)};
        const double s = std::max(norm(a), norm(b)), tof = std::pow(10.0, -2 + 4 * U(g)) * s * std::sqrt(s / mu);
        const auto all = glam::solve_all(a, b, tof, mu, 3, glam::Direction::prograde, w);
        for (const auto& r : all.solutions) {
            glam::Options o;
            o.revolutions = r.revolutions;
            o.branch = r.branch == glam::Branch::short_period ? r.branch : glam::Branch::long_period;
            o.plane_normal = w;
            const auto one = glam::solve(a, b, tof, mu, o);
            differ += !(one.ok() && one.v1 == r.v1 && one.v2 == r.v2);
            ++n;
        }
    }
    CHECK(n > 60000 && differ == 0, "solve_all and solve: %d of %d differ", differ, n);
    // the largest M of an int (an overflow here shows under the undefined-behaviour sanitizer)
    for (const Vec3& b : {Vec3{0, 1, 0.01}, Vec3{1, 1e-4, 1e-6}})
        for (auto br : {glam::Branch::short_period, glam::Branch::long_period}) {
            const auto r = glam::solve({1, 0, 0}, b, 1e12, 1.0, {2147483647, br});
            CHECK(r.ok() && std::fabs(sma({1, 0, 0}, r.v1, 1.0) / std::cbrt(std::pow(1e12 / (2 * glam::kPi * 2147483647.0), 2)) - 1) < 1.0,
                  "M = INT_MAX status %d", (int)r.status);
        }
}

// ------------------------------------------------------------------------------------- linkage
}  // namespace
const void* glam_test_table_address_tu2();
glam::Result glam_test_solve_tu2();
namespace {
void linkage() {
    CHECK(glam_test_table_address_tu2() == (const void*)&glam_table::cell[0][0], "tables duplicated across translation units");
    const glam::Result a = glam_test_solve_tu2(), b = glam::solve({1, 0, 0}, {0, 1, 0}, 1.0, 1.0);
    CHECK(a.ok() && a.v1 == b.v1 && a.v2 == b.v2, "same result from both translation units");
}
}  // namespace

int main(int argc, char** argv) {
    const std::string suite = argc > 1 ? argv[1] : "all";
    const std::string dir = argc > 2 ? argv[2] : "tests/data";
    struct { const char* name; void (*fn)(); } plain[] = {
        {"known", known}, {"status", status}, {"roundtrip", roundtrip}, {"branches", branches},
        {"scaling", scaling}, {"units", units}, {"plane", plane}, {"sensitivities", sensitivities}, {"threads", threads}, {"batch", batch}, {"backup", backup}, {"same_bits", same_bits}, {"linkage", linkage}};
    bool ran = false;
    for (auto& s : plain)
        if (suite == "all" || suite == s.name) { std::printf("[%s]\n", s.name); s.fn(); ran = true; }
    if (suite == "all" || suite == "reference") { std::printf("[reference]\n"); reference(dir); ran = true; }
    if (suite == "all" || suite == "near_minimum") { std::printf("[near_minimum]\n"); near_minimum(dir); ran = true; }
    if (suite == "all" || suite == "short_flights") { std::printf("[short_flights]\n"); short_flights(); ran = true; }
    if (suite == "all" || suite == "error_estimate") { std::printf("[error_estimate]\n"); error_estimate(dir); ran = true; }
    if (suite == "all" || suite == "sens_extreme") { std::printf("[sens_extreme]\n"); sens_extreme(dir); ran = true; }
    if (suite == "all" || suite == "sens_attack") { std::printf("[sens_attack]\n"); sens_attack(dir); ran = true; }
    if (suite == "all" || suite == "table_edges") { std::printf("[table_edges]\n"); table_edges(dir); ran = true; }
    if (!ran) { std::printf("unknown suite %s\n", suite.c_str()); return 2; }
    std::printf("%d checks, %d failures\n", g_checks, g_fail);
    return g_fail ? 1 : 0;
}
