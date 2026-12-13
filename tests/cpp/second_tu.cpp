// Second translation unit including every public header: linking it with test_glam.cpp checks that
// the headers define nothing with external linkage twice (ODR) and that the tables exist once.
#include <glam/glam.hpp>
#include <glam/lambert.hpp>
#include <glam/sens.hpp>
#include <glam/version.hpp>

const void* glam_test_table_address_tu2() { return &glam_table::coef[0][0]; }
glam::Result glam_test_solve_tu2() { return glam::solve({1, 0, 0}, {0, 1, 0}, 1.0, 1.0); }
