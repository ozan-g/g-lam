#include <glam/lambert.hpp>
#include <cstdio>
int main() {
    const auto s = glam::solve({1, 0, 0}, {0, 1, 0}, glam::kPi / 2, 1.0);
    std::printf("g-lam %s: |v1 - (0,1,0)| = %.1e\n", glam::version(), std::fabs(s.v1[1] - 1.0) + std::fabs(s.v1[0]));
    return s.ok() && std::fabs(s.v1[1] - 1.0) < 1e-14 ? 0 : 1;
}
