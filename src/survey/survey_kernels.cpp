// Kernels for the C++ survey ports (compiled separately, like src/bench/kernels.cpp). mu = 1, prograde.
#include <cmath>
#include "fex_lambert.hpp"
extern "C" {
int k_fex(const double* r1, const double* r2, double tof, double th, double* v1, double* v2) {
    return fex_lambert::solve(r1, r2, th > M_PI ? -tof : tof, 0, 1.0, v1, v2);
}
int km_fex(const double* r1, const double* r2, double tof, double th, int M, double* o) {
    const double t = th > M_PI ? -tof : tof;
    return fex_lambert::solve(r1, r2, t, M, 1.0, o, o + 3) && fex_lambert::solve(r1, r2, t, -M, 1.0, o + 6, o + 9);
}
}
#include "lh_ports.hpp"
extern "C" {
int k_thorne(const double* r1, const double* r2, double tof, double, double* v1, double* v2) { return lh::thorne::solve(1.0, r1, r2, tof, v1, v2); }
int k_der(const double* r1, const double* r2, double tof, double, double* v1, double* v2) { return lh::der::solve(1.0, r1, r2, tof, 0, true, v1, v2); }
int km_der(const double* r1, const double* r2, double tof, double, int M, double* o) {
    return lh::der::solve(1.0, r1, r2, tof, M, true, o, o + 3) && lh::der::solve(1.0, r1, r2, tof, M, false, o + 6, o + 9);
}
}
