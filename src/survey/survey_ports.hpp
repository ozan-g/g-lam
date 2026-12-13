// C++ ports of further solvers for the survey; kernels in survey_kernels.cpp.
#pragma once
extern "C" {
int k_fex(const double*, const double*, double, double, double*, double*);
int km_fex(const double*, const double*, double, double, int, double*);
int k_thorne(const double*, const double*, double, double, double*, double*);
int k_der(const double*, const double*, double, double, double*, double*);
int km_der(const double*, const double*, double, double, int, double*);
}
#define SURVEY_ZERO {"fex_oldenhuis", k_fex}, {"lh_thorne", k_thorne}, {"lh_der", k_der},
#define SURVEY_MREV {"fex_oldenhuis", km_fex}, {"lh_der", km_der},
