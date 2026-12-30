#include <glam/glam_c.h>
#include <math.h>
#include <stdio.h>
int main(void) {
    const double r1[3] = {1, 0, 0}, r2[3] = {0, 1, 0};
    double v1[3], v2[3];
    int st = glam_solve(r1, r2, 1.5707963267948966, 1.0, 0, 0, GLAM_LONG_PERIOD, v1, v2);
    printf("g-lam %s (C): status %d, tables in use: %d\n", glam_version(), st, glam_uses_tables());
    return st == GLAM_OK && fabs(v1[1] - 1.0) < 1e-14 ? 0 : 1;
}
