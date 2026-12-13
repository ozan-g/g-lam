// Write a named test set to a binary file: int64 n, then n records of
// 8 doubles {r1[3], r2[3], tof, theta}.  Usage: gencases <set> <n> <seed> <out>
#include <cstdio>
#include <cstring>
#include <string>
#include "sets.hpp"

int main(int argc, char** argv) {
    if (argc < 5) { std::fprintf(stderr, "usage: gencases <set> <n> <seed> <out>\n"); return 1; }
    const std::string name = argv[1];
    const size_t n = std::stoul(argv[2]);
    const uint64_t seed = std::stoull(argv[3]);
    for (auto& sp : all_sets()) {
        if (name != sp.name) continue;
        auto cs = make_set(sp, n, seed);
        FILE* f = std::fopen(argv[4], "wb");
        const int64_t nn = (int64_t)n;
        std::fwrite(&nn, 8, 1, f);
        for (auto& k : cs) {
            double rec[8] = {k.r1[0], k.r1[1], k.r1[2], k.r2[0], k.r2[1], k.r2[2], k.tof, k.theta};
            std::fwrite(rec, 8, 8, f);
        }
        std::fclose(f);
        return 0;
    }
    std::fprintf(stderr, "unknown set %s\n", name.c_str());
    return 1;
}
