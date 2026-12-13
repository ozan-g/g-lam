// Reads lines "lambda sigma2 x" and prints T(x) from: this work, Izzo (2015, kep3 port), Gooding (1990 port).
// All in Izzo's normalisation T = sqrt(2 mu / s^3) tof.
#include <cstdio>
#include "../../../include/glam/tof.hpp"
#include "../../../src/baselines/izzo_lean.hpp"
#include "gooding_tlamb.hpp"
int main() {
    double l, s2, x;
    while (std::scanf("%lf %lf %lf", &l, &s2, &x) == 3) {
        glam::LamCtx k{l, l * l, l * l * l, s2};
        izzo_lean::Ctx c{l};
        std::printf("%.17g %.17g %.17g\n", glam::tof(k, x), izzo_lean::x2tof(c, x, 0), 0.5 * gooding_port::tlamb(0, l, s2, x));
    }
}
