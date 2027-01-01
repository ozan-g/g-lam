// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
/* g-lam: C interface (shared library libglam / glam.dll).
 *
 * Lambert's problem: given positions r1, r2, a time of flight tof > 0 and the gravitational
 * parameter mu > 0, find the terminal velocities v1, v2 of the connecting Keplerian arc.
 * Units are any consistent set.
 *
 * Conventions
 *   retrograde = 0: motion counter-clockwise about +z (the angular momentum has a positive
 *                   z component); 1: the opposite direction.
 *   M          = number of complete revolutions (0, 1, 2, ...).
 *   branch     = for M >= 1: GLAM_SHORT_PERIOD (-1, smaller semi-major axis) or
 *                GLAM_LONG_PERIOD (+1, larger semi-major axis); ignored for M = 0.
 *   Sensitivities: z = (v1, v2) (6), y = (r1, r2, tof) (7).
 *                  dz[j*7 + i]           = d z_j / d y_i
 *                  d2z[(j*7 + i)*7 + k]  = d2 z_j / d y_i d y_k
 *
 * Every function is reentrant and thread-safe. Outputs are written only on GLAM_OK.
 */
#ifndef GLAM_C_H
#define GLAM_C_H

#ifdef __cplusplus
extern "C" {
#endif

#if defined(GLAM_STATIC)
#define GLAM_API
#elif defined(_WIN32)
#if defined(GLAM_BUILDING_LIBRARY)
#define GLAM_API __declspec(dllexport)
#else
#define GLAM_API __declspec(dllimport)
#endif
#else
#define GLAM_API __attribute__((visibility("default")))
#endif

/* Status codes (the same values as glam::Status in lambert.hpp). */
#define GLAM_OK 0                  /* solved */
#define GLAM_NO_SOLUTION 1         /* M >= 1 and tof below the minimum time for M revolutions */
#define GLAM_INVALID_INPUT 2       /* non-finite value, tof <= 0, mu <= 0, M < 0, zero vector, bad order */
#define GLAM_DEGENERATE_GEOMETRY 3 /* r1, r2 collinear: transfer plane undefined (see glam_solve_plane) */
#define GLAM_NOT_CONVERGED 4       /* iteration failed (please report), or derivatives overflow (docs/limitations.md) */

#define GLAM_SHORT_PERIOD (-1)
#define GLAM_LONG_PERIOD 1

/* e.g. "2.2.1" */
GLAM_API const char* glam_version(void);
/* 1 if solutions are read from the tables, the fast way. 0 if not: the processor has no AVX2 and FMA, or the library was built
 * without tables (GLAM_DIRECT=OFF). Answers are as accurate either way; check this before timing anything. */
GLAM_API int glam_uses_tables(void);
/* Human-readable description of a status code. */
GLAM_API const char* glam_status_string(int status);

/* One solution. Returns a status code. */
GLAM_API int glam_solve(const double r1[3], const double r2[3], double tof, double mu, int retrograde,
                        int M, int branch, double v1[3], double v2[3]);

/* As glam_solve, with a reference normal that replaces +z as the axis defining the direction
 * (retrograde = 0: counter-clockwise about normal). For antipodal r1, r2 (to within rounding), where
 * r1 x r2 does not define a plane, the transfer plane is the one through r1, r2 whose normal is
 * closest to `normal`. normal = {0, 0, 0} behaves exactly as glam_solve. */
GLAM_API int glam_solve_plane(const double r1[3], const double r2[3], double tof, double mu, const double normal[3],
                              int retrograde, int M, int branch, double v1[3], double v2[3]);

/* Both solutions with M >= 1 revolutions, for less than the price of two calls. The same bits as glam_solve with branch -1 (short)
 * and +1 (long). On any status other than GLAM_OK the outputs are not written. */
GLAM_API int glam_solve_both(const double r1[3], const double r2[3], double tof, double mu, int retrograde, int M,
                             double v1_short[3], double v2_short[3], double v1_long[3], double v2_long[3]);

/* Every solution with 0..Mmax revolutions, ordered M = 0, (1, short), (1, long), (2, short), ...
 * Writes at most cap solutions (cap = 2 Mmax + 1 holds all of them).
 * Returns the number written (>= 1), or the negated status code on error (-GLAM_INVALID_INPUT, ...).
 * v1, v2: cap*3 doubles each; Ms, branches: cap ints each (branch 0 for M = 0). */
GLAM_API int glam_solve_all(const double r1[3], const double r2[3], double tof, double mu, int retrograde,
                            int Mmax, int cap, double* v1, double* v2, int* Ms, int* branches);

/* Largest M for which solutions exist (0: only the zero-revolution one), or -1 on invalid input. */
GLAM_API int glam_max_revolutions(const double r1[3], const double r2[3], double tof, double mu, int retrograde);

/* Minimum time of flight for M >= 1 revolutions; NaN on invalid input. */
GLAM_API double glam_minimum_tof(const double r1[3], const double r2[3], double mu, int retrograde, int M);

/* One solution with sensitivities. order = 1 (d2z may be NULL) or 2. Returns a status code. */
GLAM_API int glam_solve_sens(const double r1[3], const double r2[3], double tof, double mu, int retrograde,
                             int M, int branch, int order, double v1[3], double v2[3], double* dz, double* d2z);

/* Upper estimate of the relative error of v1 and v2, from the first derivatives dz of glam_solve_sens for
 * the same problem (see error_estimate in lambert.hpp). An estimate, not a proven bound. */
GLAM_API double glam_error_estimate(const double r1[3], const double r2[3], double tof, const double v1[3],
                                    const double v2[3], const double* dz);

/* Batch versions over n independent problems (row-major: r1[n][3], r2[n][3], tof[n], v1[n][3], ...;
 * dz[n][42], d2z[n][294]). status[n] receives each problem's status code.
 * Returns the number of problems solved. nthreads <= 0 uses all hardware threads. */
GLAM_API int glam_solve_batch(int n, const double* r1, const double* r2, const double* tof, double mu,
                              int retrograde, int M, int branch, double* v1, double* v2, int* status, int nthreads);
/* As glam_solve_batch, but every problem has its own settings: mu[n], retrograde[n], M[n], branch[n].
 * retrograde, M and branch may be NULL (all prograde, all M = 0, all long-period). */
GLAM_API int glam_solve_rows(int n, const double* r1, const double* r2, const double* tof, const double* mu,
                             const int* retrograde, const int* M, const int* branch, double* v1, double* v2, int* status,
                             int nthreads);
/* Both solutions with M >= 1 revolutions of every problem. Rows whose status is not GLAM_OK are not written. */
GLAM_API int glam_solve_both_batch(int n, const double* r1, const double* r2, const double* tof, double mu, int retrograde,
                                   int M, double* v1_short, double* v2_short, double* v1_long, double* v2_long, int* status,
                                   int nthreads);
GLAM_API int glam_solve_sens_batch(int n, const double* r1, const double* r2, const double* tof, double mu,
                                   int retrograde, int M, int branch, int order, double* v1, double* v2,
                                   double* dz, double* d2z, int* status, int nthreads);

#ifdef __cplusplus
}
#endif
#endif
