#include <glam/lambert.hpp>
#include <cstdio>
int main() {
    const auto s = glam::solve({1, 0, 0}, {0, 1, 0}, glam::kPi / 2, 1.0);
    std::printf("g-lam %s, tables in use: %s\n", glam::version(), glam::uses_tables() ? "yes" : "no");
    return s.ok() && std::fabs(s.v1[1] - 1.0) < 1e-14 && glam::uses_tables() ? 0 : 1;
}
