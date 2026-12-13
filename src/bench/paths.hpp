// Portable locations for benchmark data (override with environment variables).
#pragma once
#include <cstdio>
#include <cstdlib>
inline const char* env_or(const char* name, const char* dflt) { const char* v = std::getenv(name); return v && *v ? v : dflt; }
inline const char* ivlam_tree_path() {
    return env_or("GLAM_IVLAM_TREE", "baselines/ivlam2/ivLamV2p41_738416p65617/fortranInterface/ivLamTree_20210202_160219_i2d8.bin");
}
inline const char* ivlam1_dir() {
    return env_or("GLAM_IVLAM1_DIR", "baselines/ivlam1/coeffs/ivLam_ceoffs_hiRes_0revOnly/binLambert_20180316-001310runM1em7/");
}
inline const char* null_device() {
#ifdef _WIN32
    return "NUL";
#else
    return "/dev/null";
#endif
}
