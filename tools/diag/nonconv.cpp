// Counts non-converged returns (-2 / -1) of the core solver on case files.
#include "../../include/glam/glam.hpp"
#include <cstdio>
#include <cstdint>
#include <vector>
int main(int argc, char** argv) {
    for (int a = 1; a < argc; ++a) {
        FILE* f = std::fopen(argv[a], "rb"); int64_t n; std::fread(&n, 8, 1, f);
        bool mrev = std::string(argv[a]).find("mrev") != std::string::npos;
        int w = mrev ? 9 : 8; long nc = 0, ns = 0, itmax = 0; double itsum = 0;
        for (int64_t i = 0; i < n; ++i) {
            double r[9]; std::fread(r, 8, w, f);
            double v1[3], v2[3], v3[3], v4[3];
            if (!mrev) { int it = glam::solve0(r, r + 3, r[6], 1.0, false, v1, v2); if (it < 0) ++nc; else { itsum += it; itmax = std::max<long>(itmax, it);} }
            else { glam::MrevStats st{}; int k = glam::solveM(r, r + 3, r[6], 1.0, false, (int)r[8], v1, v2, v3, v4, &st); if (k == -2) ++nc; if (k == 0) ++ns; if (k == 2) { itsum += st.it_long + st.it_short; itmax = std::max<long>(itmax, std::max(st.it_long, st.it_short)); } }
        }
        std::printf("%-40s n=%lld nonconv=%ld nosol=%ld mean_it=%.2f max_it=%ld\n", argv[a], (long long)n, nc, ns, itsum / n, itmax);
        std::fclose(f);
    }
}
