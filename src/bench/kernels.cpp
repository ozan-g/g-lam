// Solver kernels behind a C interface, so the same source can be compiled by different compilers
// (clang or GCC) and linked into one harness (bench_same.cpp). Only numeric code lives here; the
// harness (I/O, timing) is shared, so every solver pays the same call overhead.
// Zero-rev: k_<name>(r1, r2, tof, theta, v1, v2) -> 1 ok / 0 fail (mu = 1, prograde).
// Multi-rev: km_<name>(r1, r2, tof, theta, M, out[12]) -> 1 if both solutions found
//            (out = v1, v2 of one branch, then the other; the harness matches branches).
#include <cmath>
#include "../../include/glam/lambert.hpp"
#include "../baselines/izzo_lean.hpp"
#include "../baselines/gooding_full.hpp"
#include "../baselines/classic.hpp"

extern "C" {
const char* k_compiler() {
#if defined(__clang__)
    return "clang " __clang_version__;
#elif defined(__GNUC__)
    return "gcc " __VERSION__;
#else
    return "unknown";
#endif
}
int k_glam(const double* r1, const double* r2, double tof, double, double* v1, double* v2) {
    return glam::solve(r1, r2, tof, 1.0, glam::Options{}, v1, v2) == glam::Status::ok;
}
int k_izzo(const double* r1, const double* r2, double tof, double, double* v1, double* v2) { return izzo_lean::solve0(r1, r2, tof, 1.0, false, v1, v2) > 0; }
int k_gooding(const double* r1, const double* r2, double tof, double, double* v1, double* v2) {
    double a[2][3], b[2][3];
    const int n = gooding_full::solve(r1, r2, tof, 1.0, 0, a, b);
    for (int j = 0; j < 3; ++j) { v1[j] = a[0][j]; v2[j] = b[0][j]; }
    return n >= 1;
}
int k_mcelreath(const double* r1, const double* r2, double tof, double, double* v1, double* v2) { return classic::mcelreath::solve(r1, r2, tof, 1.0, 0, true, v1, v2); }
int k_vallado(const double* r1, const double* r2, double tof, double, double* v1, double* v2) {
    constexpr double L = 6778.0, MU = 398600.4418;  // Vallado's native units (see bench.cpp)
    const double Ts = std::sqrt(L * L * L / MU), V = L / Ts;
    const double a[3] = {r1[0] * L, r1[1] * L, r1[2] * L}, b[3] = {r2[0] * L, r2[1] * L, r2[2] * L};
    const double t = tof * Ts;
    const int ok = classic::vallado::solve(a, b, t, MU, v1, v2, 1e-7 / t, 40);
    for (int j = 0; j < 3; ++j) { v1[j] /= V; v2[j] /= V; }
    return ok;
}
int k_battin(const double* r1, const double* r2, double tof, double, double* v1, double* v2) { return classic::vallado::battin(r1, r2, tof, 1.0, v1, v2); }
int k_avanzini(const double* r1, const double* r2, double tof, double, double* v1, double* v2) { return classic::avanzini::solve(r1, r2, tof, 1.0, v1, v2); }
int k_gauss(const double* r1, const double* r2, double tof, double, double* v1, double* v2) { return classic::gauss::solve(r1, r2, tof, 1.0, v1, v2); }

int km_glam(const double* r1, const double* r2, double tof, double, int M, double* o) {
    glam::AllSolver p(r1, r2, tof, 1.0, false, nullptr);
    glam::Solution s[2];
    if (p.pair(M, s) != 2) return 0;
    for (int b = 0; b < 2; ++b)
        for (int j = 0; j < 3; ++j) { o[6 * b + j] = s[b].v1[j]; o[6 * b + 3 + j] = s[b].v2[j]; }
    return 1;
}
int km_izzo(const double* r1, const double* r2, double tof, double, int M, double* o) { return izzo_lean::solveM(r1, r2, tof, 1, false, M, o, o + 3, o + 6, o + 9) == 2; }
int km_gooding(const double* r1, const double* r2, double tof, double, int M, double* o) {
    double a[2][3], b[2][3];
    if (gooding_full::solve(r1, r2, tof, 1.0, M, a, b) != 2) return 0;
    for (int j = 0; j < 3; ++j) { o[j] = a[0][j]; o[3 + j] = b[0][j]; o[6 + j] = a[1][j]; o[9 + j] = b[1][j]; }
    return 1;
}
int km_mcelreath(const double* r1, const double* r2, double tof, double, int M, double* o) {
    return classic::mcelreath::solve(r1, r2, tof, 1.0, M, true, o, o + 3) && classic::mcelreath::solve(r1, r2, tof, 1.0, M, false, o + 6, o + 9);
}
}
