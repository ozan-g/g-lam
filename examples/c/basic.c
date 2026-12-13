/* g-lam C example (link against libglam). */
#include <glam/glam_c.h>

#include <stdio.h>

int main(void) {
    const double r1[3] = {5000, 10000, 2100}, r2[3] = {-14600, 2500, 7000};  /* km */
    double v1[3], v2[3];
    const int status = glam_solve(r1, r2, 3600.0, 398600.0, /*retrograde=*/0, /*M=*/0, GLAM_LONG_PERIOD, v1, v2);
    if (status != GLAM_OK) {
        printf("error: %s\n", glam_status_string(status));
        return 1;
    }
    printf("g-lam %s\nv1 = [%.6f %.6f %.6f] km/s\nv2 = [%.6f %.6f %.6f] km/s\n", glam_version(), v1[0], v1[1], v1[2], v2[0], v2[1],
           v2[2]);
    return 0;
}
