// One ablation variant of g-lam, compiled with -DVAR=<name> and zero or more -DGLAM_ABL_* switches.
// The namespace is renamed so several variants can be linked into one harness (bench_abl.cpp).
#include <cmath>
#define CAT2(a, b) a##b
#define CAT(a, b) CAT2(a, b)
#define glam CAT(glam_, VAR)
#include "../../include/glam/glam.hpp"
extern "C" {
int CAT(VAR, _solve0)(const double* r1, const double* r2, double tof, double* v1, double* v2, int* it) {
    *it = glam::solve0(r1, r2, tof, 1.0, false, v1, v2);
    return *it > 0 && std::isfinite(v1[0] + v1[1] + v1[2] + v2[0] + v2[1] + v2[2]);
}
int CAT(VAR, _solveM)(const double* r1, const double* r2, double tof, int M, double* o, int* it) {
    glam::MrevStats st{0, 0, 0};
    const int k = glam::solveM(r1, r2, tof, 1.0, false, M, o, o + 3, o + 6, o + 9, &st);
    *it = st.it_min + st.it_long + st.it_short;
    return k == 2;
}
int CAT(VAR, _solve_all)(const double* r1, const double* r2, double tof, int Mmax, double* v1, int cap) {
    static thread_local glam::Solution buf[4096];
    const int n = glam::solve_all(r1, r2, tof, 1.0, false, Mmax, buf, cap < 4096 ? cap : 4096);
    for (int i = 0; i < n; ++i) for (int j = 0; j < 3; ++j) v1[3 * i + j] = buf[i].v1[j];
    return n;
}
}
