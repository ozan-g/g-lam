// C++ port of the grading step of validation/sens_validate.py (no Python needed), for the Windows
// test kit. The references are the 60-digit finite-difference J and H of sens_validate.py build,
// converted from data/val/sens_<family>.npz by tools/sens_npz_to_bin.py.
//
//   sens_grade lines <sens.bin>              -> problem lines for sens_dump_ivlam (stdin format)
//   sens_grade grade <sens.bin> [ivlam.out]  -> the same summary lines as sens_validate.py grade
//
// Per solution: error = max |entry error| / max |reference entry|, over the 42 entries of J and the
// 294 of H. Quantiles are NumPy's default (linear interpolation) over the finite errors; "failed"
// counts the solutions without a finite error (not solved). g-lam is called through the C API
// batch routine, exactly as geelam.sensitivities does in the Python grader.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include "../../include/glam/glam_c.h"

struct Data { int64_t n = 0; std::vector<double> y, J, H; };  // y: n x 9 (r1, r2, tof, M, branch)

static Data load(const char* p) {
    FILE* f = std::fopen(p, "rb");
    if (!f) { std::perror(p); std::exit(1); }
    Data d;
    if (std::fread(&d.n, 8, 1, f) != 1) { std::fprintf(stderr, "bad file %s\n", p); std::exit(1); }
    d.y.resize(9 * d.n); d.J.resize(42 * d.n); d.H.resize(294 * d.n);
    if (std::fread(d.y.data(), 8, d.y.size(), f) != d.y.size() || std::fread(d.J.data(), 8, d.J.size(), f) != d.J.size() ||
        std::fread(d.H.data(), 8, d.H.size(), f) != d.H.size()) { std::fprintf(stderr, "truncated %s\n", p); std::exit(1); }
    std::fclose(f);
    return d;
}
static double rel(const double* a, const double* b, int m) {
    double num = 0, den = 0;
    for (int i = 0; i < m; ++i) { num = std::max(num, std::fabs(a[i] - b[i])); den = std::max(den, std::fabs(b[i])); }
    return num / den;  // NaN entries propagate as in NumPy only through the comparison below
}
// NumPy-compatible max: NaN if any entry difference is NaN
static double rel_np(const double* a, const double* b, int m) {
    for (int i = 0; i < m; ++i) if (std::isnan(a[i] - b[i])) return NAN;
    return rel(a, b, m);
}
static double quant(const std::vector<double>& s, double p) {  // s sorted, finite
    if (s.empty()) return NAN;
    const double pos = p * (double)(s.size() - 1);
    const size_t lo = (size_t)std::floor(pos), hi = std::min(lo + 1, s.size() - 1);
    return s[lo] + (s[hi] - s[lo]) * (pos - (double)lo);
}
static void line(const char* name, const std::vector<double>& a, const std::vector<double>& b) {
    std::vector<double> fa, fb; size_t failed = 0;
    for (double x : a) { if (std::isfinite(x)) fa.push_back(x); else ++failed; }
    for (double x : b) if (std::isfinite(x)) fb.push_back(x);
    std::sort(fa.begin(), fa.end()); std::sort(fb.begin(), fb.end());
    std::printf("  %-7s J: median %.1e p99.9 %.1e max %.1e | H: median %.1e p99.9 %.1e max %.1e | failed %zu\n", name,
                quant(fa, .5), quant(fa, .999), quant(fa, 1), quant(fb, .5), quant(fb, .999), quant(fb, 1), failed);
}

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: sens_grade lines|grade <sens.bin> [ivlam.out]\n"); return 1; }
    const Data d = load(argv[2]);
    const int64_t n = d.n;
    if (!std::strcmp(argv[1], "lines")) {
        for (int64_t k = 0; k < n; ++k) {
            const double* y = &d.y[9 * k];
            for (int i = 0; i < 7; ++i) std::printf("%.17g ", y[i]);  // repr(float) round-trips; %.17g does too
            std::printf("%d %d\n", (int)y[7], (int)y[8]);
        }
        return 0;
    }
    std::vector<double> eJ(n, INFINITY), eH(n, INFINITY);
    // group by (M, branch) like the Python grader, then one batch call per group
    std::vector<std::pair<int, int>> groups;
    for (int64_t k = 0; k < n; ++k) groups.emplace_back((int)d.y[9 * k + 7], (int)d.y[9 * k + 8]);
    std::sort(groups.begin(), groups.end()); groups.erase(std::unique(groups.begin(), groups.end()), groups.end());
    for (auto [M, br] : groups) {
        std::vector<int64_t> idx;
        for (int64_t k = 0; k < n; ++k) if ((int)d.y[9 * k + 7] == M && (int)d.y[9 * k + 8] == br) idx.push_back(k);
        const int m = (int)idx.size();
        std::vector<double> r1(3 * m), r2(3 * m), t(m), v1(3 * m), v2(3 * m), J(42 * m), H(294 * m);
        std::vector<int> st(m);
        for (int i = 0; i < m; ++i) {
            const double* y = &d.y[9 * idx[i]];
            std::memcpy(&r1[3 * i], y, 24); std::memcpy(&r2[3 * i], y + 3, 24); t[i] = y[6];
        }
        glam_solve_sens_batch(m, r1.data(), r2.data(), t.data(), 1.0, 0, M, br < 0 ? -1 : 1, 2, v1.data(), v2.data(),
                              J.data(), H.data(), st.data(), 0);
        for (int i = 0; i < m; ++i) {
            if (st[i] != 0) continue;
            eJ[idx[i]] = rel_np(&J[42 * i], &d.J[42 * idx[i]], 42);
            eH[idx[i]] = rel_np(&H[294 * i], &d.H[294 * idx[i]], 294);
        }
    }
    std::printf("%s: %lld solutions (error = max |entry error| / max |entry|, per solution)\n", argv[2], (long long)n);
    line("g-lam", eJ, eH);
    if (argc > 3) {  // ivLam2 output of sens_dump_ivlam: "status v1 v2 J(42) H(294)" per line
        FILE* f = std::fopen(argv[3], "r");
        if (!f) { std::perror(argv[3]); return 1; }
        std::vector<double> iJ(n, INFINITY), iH(n, INFINITY);
        std::string buf; int64_t k = 0; int c;
        std::vector<double> a(342);
        while (k < n) {
            buf.clear();
            while ((c = std::fgetc(f)) != EOF && c != '\n') buf.push_back((char)c);
            if (c == EOF && buf.empty()) break;
            if (buf.size() < 2 || !(buf[1] == ' ' && (buf[0] == '0' || buf[0] == '1'))) continue;  // ivLam status chatter
            if (buf[0] == '1') {
                const char* p = buf.c_str() + 2; char* e;
                for (int i = 0; i < 342; ++i) { a[i] = std::strtod(p, &e); p = e; }
                iJ[k] = rel_np(&a[6], &d.J[42 * k], 42);
                iH[k] = rel_np(&a[48], &d.H[294 * k], 294);
            }
            ++k;
        }
        std::fclose(f);
        if (k != n) { std::printf("expected %lld ivLam records, got %lld\n", (long long)n, (long long)k); return 1; }
        line("ivLam2", iJ, iH);
    }
    return 0;
}
