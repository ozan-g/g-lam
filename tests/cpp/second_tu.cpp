// Second translation unit including every public header: linking it with test_glam.cpp checks that
// the headers define nothing with external linkage twice (ODR) and that the tables exist once.
// The names that <windows.h> defines as macros are defined here too, so that no header of g-lam uses one by accident.
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <system_error>
#include <thread>
#include <vector>
#if defined(__ARM_NEON)
#include <arm_neon.h>
#elif defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif
#ifdef _WIN32
#include <windows.h>  // without NOMINMAX on purpose: min and max are macros too
#else
#define far
#define near
#define small char
#define hyper long
#define interface struct
#define pascal
#define cdecl
#define IN
#define OUT
#define OPTIONAL
#define CONST const
#define VOID void
#define TRUE 1
#define FALSE 0
#define ERROR 0
#define DELETE 1
#define IGNORE 0
#define STRICT 1
#define min(a, b) (((a) < (b)) ? (a) : (b))
#define max(a, b) (((a) > (b)) ? (a) : (b))
#endif

#include <glam/glam.hpp>
#include <glam/lambert.hpp>
#include <glam/sens.hpp>
#include <glam/version.hpp>

const void* glam_test_table_address_tu2() { return &glam_table::cell[0][0]; }
glam::Result glam_test_solve_tu2() { return glam::solve({1, 0, 0}, {0, 1, 0}, 1.0, 1.0); }
