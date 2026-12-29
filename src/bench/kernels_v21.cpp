// g-lam 2.1 as its users call it: the public functions of the C library (libglam), behind the kernel
// interface of kernels.cpp. Linked only into the comparison built by validation/v21/compare.sh.
#include <glam/glam_c.h>
extern "C" {
int k_glam21(const double* r1, const double* r2, double tof, double, double* v1, double* v2) {
    return glam_solve(r1, r2, tof, 1.0, 0, 0, 1, v1, v2) == 0;
}
// both solutions of one M, one call
int km_glam21(const double* r1, const double* r2, double tof, double, int M, double* o) {
    return glam_solve_both(r1, r2, tof, 1.0, 0, M, o, o + 3, o + 6, o + 9) == 0;
}
// the same two solutions from two calls, the way EXCALI and ConfluentContour have to be called
int km_glam21_two(const double* r1, const double* r2, double tof, double, int M, double* o) {
    const int a = glam_solve(r1, r2, tof, 1.0, 0, M, -1, o, o + 3), b = glam_solve(r1, r2, tof, 1.0, 0, M, 1, o + 6, o + 9);
    return a == 0 && b == 0;
}
}
