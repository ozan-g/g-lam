// Benchmark adapter for Fastlambert (Lundeen Cahilly, MIT licence, https://github.com/lundeen06/fastlambert,
// fetched into baselines/fastlambert; not redistributed). Calls its portable scalar solver,
// fastlambert::solve, through the same zero-revolution kernel signature as every other surveyed solver.
#include <cmath>
#include <fastlambert/lambert.hpp>
extern "C" int k_fastlambert(const double* a, const double* b, double t, double th, double* v1, double* v2) {
    const auto r = fastlambert::solve({a[0], a[1], a[2]}, {b[0], b[1], b[2]}, t, 1.0, th > M_PI);
    v1[0] = r.v1.x; v1[1] = r.v1.y; v1[2] = r.v1.z; v2[0] = r.v2.x; v2[1] = r.v2.y; v2[2] = r.v2.z;
    return r.status == fastlambert::Status::success;
}
