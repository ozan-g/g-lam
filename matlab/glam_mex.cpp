// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// g-lam MEX gateway (MATLAB and GNU Octave).
// Build: >> glam_build                    in MATLAB and Octave, with the tables
//        mex -O CXXFLAGS="$CXXFLAGS -std=c++17" -I../include glam_mex.cpp    MATLAB, this file alone, without them
//        mkoctfile --mex -O -I../include glam_mex.cpp                        Octave, the same
// Usage (see the glam_*.m wrappers):
//   [v1, v2, status]            = glam_mex('solve', r1, r2, tof, mu, M, branch, retrograde)
//   [v1, v2, M, branch, status] = glam_mex('solve_all', r1, r2, tof, mu, Mmax, retrograde)
//   [v1, v2, J, H, status]      = glam_mex('sens', r1, r2, tof, mu, M, branch, order, retrograde)
//   m                           = glam_mex('max_revolutions', r1, r2, tof, mu, retrograde)
//   t                           = glam_mex('minimum_tof', r1, r2, 1, mu, M, retrograde)
//   s                           = glam_mex('status_string', code)
//   t                           = glam_mex('tables')     true: solutions are read from tables (built by glam_build)
// r1, r2: 3 x n (or n x 3 when n ~= 3); tof: 1 x n. Several problems are solved per call.
// status: 0 solved, 1 no solution for this M, 2 invalid input, 3 degenerate geometry, 4 not converged.
#include "mex.h"

#include <cstring>
#include <string>
#include <vector>

#include "../include/glam/lambert.hpp"

namespace {

double scalar(const mxArray* a, const char* what) {
    if (!mxIsDouble(a) || mxIsComplex(a) || mxGetNumberOfElements(a) != 1) mexErrMsgIdAndTxt("glam:input", "%s must be a real scalar", what);
    return mxGetScalar(a);
}

int integer(const mxArray* a, const char* what) {
    const double v = scalar(a, what);
    if (v != (double)(int)v) mexErrMsgIdAndTxt("glam:input", "%s must be an integer", what);
    return (int)v;
}

// A true/false setting: 0 or 1. Text converted by double() gives character codes or NaN, which would count as true.
bool flag(const mxArray* a, const char* what) {
    const double v = scalar(a, what);
    if (!(v == 0 || v == 1)) mexErrMsgIdAndTxt("glam:input", "%s must be true or false", what);
    return v == 1;
}

// Returns 3 x n column-major data (copying/transposing if the user passed n x 3).
std::vector<double> vecs(const mxArray* a, const char* what, size_t& n) {
    if (!mxIsDouble(a) || mxIsComplex(a)) mexErrMsgIdAndTxt("glam:input", "%s must be real double", what);
    const size_t r = mxGetM(a), c = mxGetN(a);
    const double* p = mxGetPr(a);
    std::vector<double> out;
    if (r == 3) { n = c; out.assign(p, p + 3 * c); }
    else if (c == 3) { n = r; out.resize(3 * r); for (size_t i = 0; i < r; ++i) for (int k = 0; k < 3; ++k) out[3 * i + k] = p[i + r * k]; }
    else mexErrMsgIdAndTxt("glam:input", "%s must be 3 x n or n x 3", what);
    return out;
}

glam::Options options(int M, int br, bool retro) {
    glam::Options o;
    o.revolutions = M;
    o.branch = br < 0 ? glam::Branch::short_period : glam::Branch::long_period;
    o.direction = retro ? glam::Direction::retrograde : glam::Direction::prograde;
    return o;
}

}  // namespace

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if (nrhs < 1 || !mxIsChar(prhs[0])) mexErrMsgIdAndTxt("glam:usage", "first argument must be a command string");
    char cmdbuf[32];
    mxGetString(prhs[0], cmdbuf, sizeof cmdbuf);
    const std::string cmd = cmdbuf;
    if (cmd == "version") { plhs[0] = mxCreateString(glam::version()); return; }
    if (cmd == "tables") { plhs[0] = mxCreateLogicalScalar(glam::uses_tables()); return; }
    if (cmd == "status_string") {
        if (nrhs < 2) mexErrMsgIdAndTxt("glam:usage", "status_string needs a code");
        const int c = integer(prhs[1], "code");
        plhs[0] = mxCreateString(c >= 0 && c <= 4 ? glam::to_string((glam::Status)c) : "unknown status");
        return;
    }
    if (nrhs < 5) mexErrMsgIdAndTxt("glam:usage", "not enough arguments");
    size_t n1, n2;
    const std::vector<double> r1 = vecs(prhs[1], "r1", n1), r2 = vecs(prhs[2], "r2", n2);
    if (n1 != n2) mexErrMsgIdAndTxt("glam:input", "r1 and r2 must have the same number of columns");
    const size_t n = n1;
    if (mxGetNumberOfElements(prhs[3]) != n && mxGetNumberOfElements(prhs[3]) != 1) mexErrMsgIdAndTxt("glam:input", "tof must have one element per problem");
    if (!mxIsDouble(prhs[3]) || mxIsComplex(prhs[3])) mexErrMsgIdAndTxt("glam:input", "tof must be real double");
    const double* tofp = mxGetPr(prhs[3]);
    const bool tof1 = mxGetNumberOfElements(prhs[3]) == 1;
    const double mu = scalar(prhs[4], "mu");

    if (cmd == "solve") {
        const int M = nrhs > 5 ? integer(prhs[5], "M") : 0;
        const int br = nrhs > 6 ? integer(prhs[6], "branch") : 1;
        const bool retro = nrhs > 7 && flag(prhs[7], "retrograde");
        const glam::Options o = options(M, br, retro);
        plhs[0] = mxCreateDoubleMatrix(3, n, mxREAL);
        mxArray* o2 = mxCreateDoubleMatrix(3, n, mxREAL);
        mxArray* os = mxCreateDoubleMatrix(1, n, mxREAL);
        double *v1 = mxGetPr(plhs[0]), *v2 = mxGetPr(o2), *st = mxGetPr(os);
        const std::vector<double> tof = tof1 ? std::vector<double>(n, tofp[0]) : std::vector<double>(tofp, tofp + n);
        std::vector<glam::Status> status(n);
        glam::solve_batch(n, r1.data(), r2.data(), tof.data(), mu, o, v1, v2, status.data(), 1);  // the bits of glam::solve
        for (size_t i = 0; i < n; ++i) {
            const glam::Status k = status[i];
            if (k != glam::Status::ok) for (int q = 0; q < 3; ++q) v1[3 * i + q] = v2[3 * i + q] = mxGetNaN();
            st[i] = (double)(int)k;
        }
        if (nlhs > 1) plhs[1] = o2; else mxDestroyArray(o2);
        if (nlhs > 2) plhs[2] = os; else mxDestroyArray(os);
        return;
    }
    if (cmd == "solve_all") {
        if (n != 1) mexErrMsgIdAndTxt("glam:input", "solve_all takes one problem");
        const int Mmax = nrhs > 5 ? integer(prhs[5], "Mmax") : 10;
        const bool retro = nrhs > 6 && flag(prhs[6], "retrograde");
        const glam::SolutionSet s = glam::solve_all({r1[0], r1[1], r1[2]}, {r2[0], r2[1], r2[2]}, tofp[0], mu, Mmax,
                                                    retro ? glam::Direction::retrograde : glam::Direction::prograde);
        const size_t k = s.solutions.size();
        plhs[0] = mxCreateDoubleMatrix(3, k, mxREAL);
        mxArray* o2 = mxCreateDoubleMatrix(3, k, mxREAL);
        mxArray* oM = mxCreateDoubleMatrix(1, k, mxREAL);
        mxArray* oB = mxCreateDoubleMatrix(1, k, mxREAL);
        mxArray* oS = mxCreateDoubleScalar((double)(int)s.status);
        for (size_t i = 0; i < k; ++i) {
            std::memcpy(mxGetPr(plhs[0]) + 3 * i, s.solutions[i].v1.data(), 24);
            std::memcpy(mxGetPr(o2) + 3 * i, s.solutions[i].v2.data(), 24);
            mxGetPr(oM)[i] = s.solutions[i].revolutions;
            mxGetPr(oB)[i] = (double)(int)s.solutions[i].branch;
        }
        mxArray* outs[4] = {o2, oM, oB, oS};
        for (int q = 0; q < 4; ++q) { if (nlhs > q + 1) plhs[q + 1] = outs[q]; else mxDestroyArray(outs[q]); }
        return;
    }
    if (cmd == "max_revolutions" || cmd == "minimum_tof") {
        if (n != 1) mexErrMsgIdAndTxt("glam:input", "%s takes one problem", cmdbuf);
        const glam::Vec3 a{r1[0], r1[1], r1[2]}, b{r2[0], r2[1], r2[2]};
        if (cmd == "max_revolutions") {
            const bool retro = nrhs > 5 && flag(prhs[5], "retrograde");
            plhs[0] = mxCreateDoubleScalar(glam::max_revolutions(a, b, tofp[0], mu, retro ? glam::Direction::retrograde : glam::Direction::prograde));
        } else {
            const int M = nrhs > 5 ? integer(prhs[5], "M") : 1;
            const bool retro = nrhs > 6 && flag(prhs[6], "retrograde");
            plhs[0] = mxCreateDoubleScalar(glam::minimum_tof(a, b, mu, M, retro ? glam::Direction::retrograde : glam::Direction::prograde));
        }
        return;
    }
    if (cmd == "sens") {
        const int M = nrhs > 5 ? integer(prhs[5], "M") : 0;
        const int br = nrhs > 6 ? integer(prhs[6], "branch") : 1;
        const int order = nrhs > 7 ? integer(prhs[7], "order") : 2;
        const bool retro = nrhs > 8 && flag(prhs[8], "retrograde");
        if (order != 1 && order != 2) mexErrMsgIdAndTxt("glam:input", "order must be 1 or 2");
        const glam::Options o = options(M, br, retro);
        plhs[0] = mxCreateDoubleMatrix(3, n, mxREAL);
        mxArray* o2 = mxCreateDoubleMatrix(3, n, mxREAL);
        const mwSize dJ[3] = {6, 7, (mwSize)n}, dH[4] = {6, 7, 7, (mwSize)n};
        mxArray* oJ = mxCreateNumericArray(3, dJ, mxDOUBLE_CLASS, mxREAL);
        mxArray* oH = order == 2 ? mxCreateNumericArray(4, dH, mxDOUBLE_CLASS, mxREAL) : mxCreateDoubleMatrix(0, 0, mxREAL);
        mxArray* os = mxCreateDoubleMatrix(1, n, mxREAL);
        std::vector<double> J(42), H(294);
        for (size_t i = 0; i < n; ++i) {
            double* a1 = mxGetPr(plhs[0]) + 3 * i; double* a2 = mxGetPr(o2) + 3 * i;
            const glam::Status k = glam::sensitivities(&r1[3 * i], &r2[3 * i], tof1 ? tofp[0] : tofp[i], mu, o, order, a1, a2,
                                                       J.data(), order == 2 ? H.data() : nullptr);
            const bool ok = k == glam::Status::ok;
            if (!ok) for (int q = 0; q < 3; ++q) a1[q] = a2[q] = mxGetNaN();
            mxGetPr(os)[i] = (double)(int)k;
            double* Jo = mxGetPr(oJ) + 42 * i;                // MATLAB order: J(j, i) at j + 6 i
            for (int j = 0; j < 6; ++j) for (int c = 0; c < 7; ++c) Jo[j + 6 * c] = ok ? J[j * 7 + c] : mxGetNaN();
            if (order == 2) {
                double* Ho = mxGetPr(oH) + 294 * i;           // H(j, a, b) at j + 6 a + 42 b
                for (int j = 0; j < 6; ++j) for (int a = 0; a < 7; ++a) for (int b = 0; b < 7; ++b)
                    Ho[j + 6 * a + 42 * b] = ok ? H[(j * 7 + a) * 7 + b] : mxGetNaN();
            }
        }
        mxArray* outs[4] = {o2, oJ, oH, os};
        for (int q = 0; q < 4; ++q) { if (nlhs > q + 1) plhs[q + 1] = outs[q]; else mxDestroyArray(outs[q]); }
        return;
    }
    mexErrMsgIdAndTxt("glam:usage", "unknown command '%s'", cmdbuf);
}
