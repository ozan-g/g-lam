// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// What the solution tables cost in memory and cache, and what happens to the time per solve at their boundaries
// (docs/generalisation.md, docs/table_memory.md).  table_cost [cases.csv]     cases.csv: validation/v21/edge_cases
//   c++ -std=c++17 -O3 -march=native -Iinclude src/bench/table_cost.cpp -L<build> -lglam        (EXCALI too: -DWITH_EXCALI and its objects)
// "tables": the C library. "headers": the C++ headers alone (the 2.0 method, no solution tables). One solution per call, one
// thread, nanoseconds, the fastest of the repeats (with other data and cold: the median). Less than a minute.
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <psapi.h>
#elif defined(__APPLE__)
#include <libproc.h>
#include <sys/sysctl.h>
#include <unistd.h>
#else
#include <unistd.h>
#endif

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <glam/glam_c.h>
#include <glam/lambert.hpp>

struct Problem { double r1[3], r2[3], tof; int M, br; };
using Set = std::vector<Problem>;
using Fn = int (*)(const Problem&, double*);
static int with_tables(const Problem& p, double* v) { return glam_solve(p.r1, p.r2, p.tof, 1.0, 0, p.M, p.br, v, v + 3); }
static int headers(const Problem& p, double* v) {
    const glam::Options o{p.M, p.br < 0 ? glam::Branch::short_period : glam::Branch::long_period};
    return (int)glam::solve(p.r1, p.r2, p.tof, 1.0, o, v, v + 3);
}
#ifdef WITH_EXCALI
extern "C" void excali_solve(const double*, const double*, double, double, int, int, int, double*, double*, int*);
static int excali(const Problem& p, double* v) {
    int s;
    excali_solve(p.r1, p.r2, p.tof, 1.0, p.r1[0] * p.r2[1] - p.r1[1] * p.r2[0] < 0 ? -1 : 1, p.M, p.br, v, v + 3, &s);
    return s;
}
#endif
static const std::vector<std::pair<const char*, Fn>> solvers = {{"tables", with_tables}, {"headers", headers},
#ifdef WITH_EXCALI
    {"EXCALI", excali},
#endif
};
static double now() { return std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static volatile double sink;

static double resident_MB() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS c;
    return K32GetProcessMemoryInfo(GetCurrentProcess(), &c, sizeof c) ? (double)c.WorkingSetSize / 1e6 : 0;
#elif defined(__APPLE__)
    rusage_info_v4 u;
    proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&u);
    return (double)u.ri_resident_size / 1e6;
#else
    long a = 0, b = 0;
    if (std::FILE* f = std::fopen("/proc/self/statm", "r")) { if (std::fscanf(f, "%ld %ld", &a, &b) != 2) b = 0; std::fclose(f); }
    return (double)b * (double)sysconf(_SC_PAGESIZE) / 1e6;
#endif
}

// random problems: any geometry with radii up to 5 apart, M = 0 (T over four decades) or M = 1 to 3
static Set draw(std::size_t n, bool multi, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> U(0, 1);
    std::normal_distribution<double> G;
    Set s(n);
    for (Problem& p : s) {
        double a = 0, b = 0, c = 0;
        for (int k = 0; k < 3; ++k) { p.r1[k] = G(g); p.r2[k] = G(g); a += p.r1[k] * p.r1[k]; b += p.r2[k] * p.r2[k]; }
        const double q = std::pow(5.0, 2 * U(g) - 1) / std::sqrt(b);
        for (int k = 0; k < 3; ++k) { p.r1[k] /= std::sqrt(a); p.r2[k] *= q; c += (p.r1[k] - p.r2[k]) * (p.r1[k] - p.r2[k]); }
        const double h = (1 + q * std::sqrt(b) + std::sqrt(c)) / 2, unit = h * std::sqrt(h / 2);
        p.M = multi ? 1 + (int)(3 * U(g)) : 0;
        p.br = multi && U(g) < .5 ? -1 : 1;
        p.tof = unit * (multi ? (3.1415926535897932 * p.M + 2) * (1 + 3 * U(g)) : std::pow(10.0, 4 * U(g) - 2));
    }
    return s;
}
// ns per solve of one pass over the set, repeated until it takes about 3 ms, the fastest of 9
static double pass(Fn f, const Set& s) {
    double v[6], best = 1e300;
    const std::size_t times = 1 + 20000 / s.size();
    for (int r = 0; r < 9; ++r) {
        const double t = now();
        for (std::size_t q = 0; q < times; ++q)
            for (const Problem& p : s) { f(p, v); sink = v[0]; }
        best = std::min(best, (now() - t) / (double)(times * s.size()));
    }
    return best;
}
static double median(std::vector<double>& d) { std::nth_element(d.begin(), d.begin() + (long)d.size() / 2, d.end()); return d[d.size() / 2]; }
static void row(const std::string& name, const Set& s) {
    std::printf("| %-44s | %7zu |", name.c_str(), s.size());
    for (const auto& f : solvers) std::printf(" %7.0f |", pass(f.second, s));
    std::puts("");
}
static void head(const char* a, const char* b) {
    std::printf("\n| %s | %s |", a, b);
    for (const auto& f : solvers) std::printf(" %s |", f.first);
    std::printf("\n|---|---|");
    for (std::size_t i = 0; i < solvers.size(); ++i) std::printf("---|");
    std::puts("");
}

int main(int argc, char** argv) {
    const double before = resident_MB();
    double v[6];
    const Set first = draw(1, false, 1);
    double t = now();
    with_tables(first[0], v);
    const double t_first = now() - t, one = resident_MB();
    const Set zero = draw(200000, false, 2), multi = draw(200000, true, 3);
    const double loaded = resident_MB();
    for (const Problem& p : zero) with_tables(p, v);
    for (const Problem& p : multi) with_tables(p, v);
    std::printf("g-lam %s, tables in use: %s, compiler: "
#ifdef __clang__
                "clang " __clang_version__
#elif defined(__GNUC__)
                "gcc " __VERSION__
#else
                "other"
#endif
                "\n", glam_version(), glam_uses_tables() ? "yes" : "NO");
    std::printf("resident memory: first solve + %.1f MB, 400,000 random problems + %.1f MB more; the first solve took %.0f us\n", one - before, resident_MB() - loaded, t_first / 1000);
    if (!glam_uses_tables()) std::puts("the figures below do not measure the tables");

    head("problems, repeated in the same order", "different problems");
    for (const std::size_t n : {std::size_t{64}, std::size_t{4096}, std::size_t{200000}}) row("M = 0", Set(zero.begin(), zero.begin() + (long)n));
    for (const std::size_t n : {std::size_t{64}, std::size_t{4096}, std::size_t{200000}}) row("M = 1 to 3", Set(multi.begin(), multi.begin() + (long)n));

    if (argc > 1) {  // the boundaries of the tables
        std::ifstream f(argv[1]);
        std::map<std::string, Set> by;
        const std::map<std::string, std::string> names = {{"plain", "random"}, {"tlong", "longest flights"}, {"tshort", "shortest flights"}, {"lambda", "angle near 0 or 360"}, {"tmin", "minimum time"}, {"seam", "seam between cells"}};
        for (std::string line; std::getline(f, line);) {
            std::vector<std::string> c;
            std::stringstream ss(line);
            for (std::string x; std::getline(ss, x, ',');) c.push_back(x);
            if (c.size() != 11 || !names.count(c[0])) continue;
            Problem p;
            p.M = std::atoi(c[2].c_str()); p.br = std::atoi(c[3].c_str()); p.tof = std::strtod(c[10].c_str(), nullptr);
            for (std::size_t k = 0; k < 3; ++k) { p.r1[k] = std::strtod(c[4 + k].c_str(), nullptr); p.r2[k] = std::strtod(c[7 + k].c_str(), nullptr); }
            const std::string m = p.M ? ", M >= 1" : ", M = 0", s = c[1] == "in" ? "last inside" : c[1] == "out" ? "first outside" : c[1] == "far" ? "further outside" : "both sides";
            by[names.at(c[0]) + m + (c[0] == "plain" ? ", inside" : ", " + s)].push_back(p);
            if (c[1] == "in" || c[1] == "out") by[(p.M ? "~ any boundary, M >= 1, " : "~ any boundary, M = 0, ") + std::string(c[0] == "plain" ? "" : "inside and outside mixed")].push_back(p);
        }
        head("problems at the boundaries, in random order", "different problems");
        std::mt19937_64 g(4);
        for (auto& e : by)
            if (e.first.back() != ' ') { std::shuffle(e.second.begin(), e.second.end(), g); row(e.first, e.second); }
    }

    // other work between the solves: 32 dependent reads of random cache lines of a block of data. The solve waits for the reads
    // and the next reads for the solve, so the processor cannot overlap the two.
    head("other data, 32 random lines of it read between solves", "without a solve");
    for (const bool m : {false, true})
        for (const std::size_t kB : {32, 256, 1024, 4096, 16384, 65536}) {
            const std::size_t lines = kB * 1024 / 64;
            std::vector<std::uint32_t> data(lines * 16), o(lines);
            std::iota(o.begin(), o.end(), 0u);
            std::shuffle(o.begin(), o.end(), std::mt19937_64(5));
            for (std::size_t i = 0; i < lines; ++i) data[o[i] * 16u] = o[(i + 1) % lines] * 16u;
            const Set& s = m ? multi : zero;
            const std::size_t n = 4000;
            std::uint32_t at = 0;
            std::size_t next = 0;
            const auto run = [&](Fn f, std::size_t from) {
                const double t0 = now();
                for (std::size_t i = 0; i < n; ++i) {
                    for (int k = 0; k < 32; ++k) at = data[at];
                    Problem p = s[(from + i) % s.size()];
                    p.tof += (double)(at >> 31);  // always 0
                    if (f) f(p, v); else v[0] = p.tof;
                    at += (std::uint32_t)(v[0] == 1.25e300);  // never
                }
                sink = at;
                return (now() - t0) / (double)n;
            };
            // all in turn, 41 times; the median of the differences to the turn without a solve
            std::vector<double> base;
            std::vector<std::vector<double>> diff(solvers.size());
            for (int r = 0; r < 41; ++r, next += n) {
                base.push_back(run(nullptr, next));
                for (std::size_t q = 0; q < solvers.size(); ++q) diff[q].push_back(run(solvers[q].second, next) - base.back());
            }
            std::printf("| %5zu kB, %-32s | %7.0f |", kB, m ? "M = 1 to 3" : "M = 0", median(base));
            for (auto& d : diff) std::printf(" %7.0f |", median(d));
            std::puts("");
        }

    // cold: 96 MB of other data written and read before every solve, so neither tables, code nor inputs are in any cache
    head("a single solve after 96 MB of other data (median)", "solves");
    std::vector<double> big(12u << 20, 1.0);
    for (const bool m : {false, true}) {
        std::vector<std::vector<double>> d(solvers.size());
        for (int i = 0; i < 200; ++i)
            for (std::size_t q = 0; q < solvers.size(); ++q) {
                double x = 0;
                for (int twice = 0; twice < 2; ++twice)
                    for (std::size_t k = 0; k < big.size(); k += 8) { big[k] += 1; x += big[k]; }
                sink = x;
                const Problem p = (m ? multi : zero)[(std::size_t)i * 997];
                const double t0 = now();
                solvers[q].second(p, v);
                sink = v[0];
                d[q].push_back(now() - t0);
            }
        std::printf("| %-44s | %7d |", m ? "M = 1 to 3" : "M = 0", 200);
        for (auto& x : d) std::printf(" %7.0f |", median(x));
        std::puts("");
    }
}
