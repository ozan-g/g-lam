/* C API test: compiled as C99 to check that the header is valid C and the library links. */
#include <glam/glam_c.h>

#include <math.h>
#include <stdio.h>
#include <string.h>

static int fails = 0;
#define CHECK(c) do { if (!(c)) { ++fails; printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #c); } } while (0)

int main(void) {
    const double r1[3] = {5000, 10000, 2100}, r2[3] = {-14600, 2500, 7000};
    double v1[3], v2[3], dz[42], d2z[294];
    double bv1[3 * 8], bv2[3 * 8], br1[3 * 8], br2[3 * 8], btof[8];
    int Ms[9], brs[9], st[8], i, n;
    double av1[27], av2[27];
    const double c1[3] = {1, 0, 0}, c2[3] = {0, 1, 0};

    CHECK(strcmp(glam_version(), "") != 0);
    CHECK(glam_uses_tables() == 0 || glam_uses_tables() == 1);
    /* Curtis Example 5.2 */
    CHECK(glam_solve(r1, r2, 3600.0, 398600.0, 0, 0, GLAM_LONG_PERIOD, v1, v2) == GLAM_OK);
    CHECK(fabs(v1[0] + 5.9925) < 1e-3 && fabs(v2[2] + 0.38529) < 1e-4);
    /* errors */
    CHECK(glam_solve(r1, r2, -1.0, 398600.0, 0, 0, 1, v1, v2) == GLAM_INVALID_INPUT);
    CHECK(glam_solve(c1, c1, 1.0, 1.0, 0, 0, 1, v1, v2) == GLAM_DEGENERATE_GEOMETRY);
    CHECK(glam_solve(c1, c2, 1.0, 1.0, 0, 5, 1, v1, v2) == GLAM_NO_SOLUTION);
    CHECK(strlen(glam_status_string(GLAM_NO_SOLUTION)) > 5);
    /* all solutions */
    n = glam_solve_all(c1, c2, 30.0, 1.0, 0, 4, 9, av1, av2, Ms, brs);
    CHECK(n == 9 && Ms[0] == 0 && Ms[1] == 1 && brs[1] == GLAM_SHORT_PERIOD && brs[2] == GLAM_LONG_PERIOD);
    CHECK(glam_solve_all(c1, c2, 30.0, 1.0, 0, 4, 0, av1, av2, Ms, brs) == -GLAM_INVALID_INPUT);
    n = glam_max_revolutions(c1, c2, 30.0, 1.0, 0);
    CHECK(n >= 4 && glam_minimum_tof(c1, c2, 1.0, 0, n) <= 30.0 && glam_minimum_tof(c1, c2, 1.0, 0, n + 1) > 30.0);
    /* sensitivities */
    CHECK(glam_solve_sens(r1, r2, 3600.0, 398600.0, 0, 0, 1, 2, v1, v2, dz, d2z) == GLAM_OK);
    CHECK(glam_solve_sens(r1, r2, 3600.0, 398600.0, 0, 0, 1, 2, v1, v2, dz, NULL) == GLAM_INVALID_INPUT);
    /* reference normal: antipodal endpoints */
    {
        const double a1[3] = {1, 0, 0}, a2[3] = {-2, 0, 0}, nz[3] = {0, 0, 1}, n0[3] = {0, 0, 0};
        CHECK(glam_solve(a1, a2, 3.0, 1.0, 0, 0, 1, v1, v2) == GLAM_DEGENERATE_GEOMETRY);
        CHECK(glam_solve_plane(a1, a2, 3.0, 1.0, n0, 0, 0, 1, v1, v2) == GLAM_DEGENERATE_GEOMETRY);
        CHECK(glam_solve_plane(a1, a2, 3.0, 1.0, nz, 0, 0, 1, v1, v2) == GLAM_OK);
        CHECK(v1[1] > 0 && v1[2] == 0);
    }
    /* batch */
    for (i = 0; i < 8; ++i) {
        memcpy(br1 + 3 * i, r1, sizeof r1); memcpy(br2 + 3 * i, r2, sizeof r2); btof[i] = 3000.0 + 100.0 * i;
    }
    btof[7] = -1.0;
    CHECK(glam_solve_batch(8, br1, br2, btof, 398600.0, 0, 0, 1, bv1, bv2, st, 2) == 7);
    CHECK(st[0] == GLAM_OK && st[7] == GLAM_INVALID_INPUT);
    /* settings per row, and both solutions at once: the same bits as single calls */
    {
        const double mu[4] = {1.0, 1.0, 2.0, 1.0};
        const int M[4] = {0, 1, 2, 1}, cw[4] = {0, 1, 0, 0}, br[4] = {1, -1, 1, 1};
        double s1[3], s2[3], l1[3], l2[3];
        int k;
        for (i = 0; i < 4; ++i) { memcpy(br1 + 3 * i, c1, sizeof c1); memcpy(br2 + 3 * i, c2, sizeof c2); btof[i] = 30.0; }
        btof[3] = 0.5;
        CHECK(glam_solve_rows(4, br1, br2, btof, mu, cw, M, br, bv1, bv2, st, 1) == 3 && st[3] == GLAM_NO_SOLUTION);
        for (i = 0; i < 3; ++i) {
            CHECK(glam_solve(c1, c2, 30.0, mu[i], cw[i], M[i], br[i], v1, v2) == GLAM_OK);
            CHECK(!memcmp(v1, bv1 + 3 * i, sizeof v1) && !memcmp(v2, bv2 + 3 * i, sizeof v2));
        }
        CHECK(glam_solve_rows(3, br1, br2, btof, mu, NULL, NULL, NULL, bv1, bv2, st, 1) == 3);
        CHECK(glam_solve_both(c1, c2, 30.0, 1.0, 0, 2, s1, s2, l1, l2) == GLAM_OK);
        CHECK(glam_solve_both(c1, c2, 30.0, 1.0, 0, 0, s1, s2, l1, l2) == GLAM_INVALID_INPUT);
        for (k = 0; k < 2; ++k) {
            CHECK(glam_solve(c1, c2, 30.0, 1.0, 0, 2, k ? 1 : -1, v1, v2) == GLAM_OK);
            CHECK(!memcmp(v1, k ? l1 : s1, sizeof v1) && !memcmp(v2, k ? l2 : s2, sizeof v2));
        }
        CHECK(glam_solve_both_batch(4, br1, br2, btof, 1.0, 0, 2, bv1, bv2, av1, av2, st, 1) == 3 && st[3] == GLAM_NO_SOLUTION);
        CHECK(!memcmp(bv1, s1, sizeof s1) && !memcmp(av2, l2, sizeof l2));
    }
    printf("C API: %d failures\n", fails);
    return fails != 0;
}
