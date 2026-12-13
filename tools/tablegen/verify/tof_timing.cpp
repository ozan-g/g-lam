// Cost of one time-of-flight evaluation: g-lam (T = eta*K + G), Izzo 2015 (kep3 port), Gooding 1990 (TLAMB port).
// Usage: tof_timing XLO XHI   (1e6 random (lambda, x), sigma in [0.1, 1], best of 5 runs, ns per call)
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <chrono>
#include <cstdio>
#include <vector>
#include <random>
#include "../../../include/glam/tof.hpp"
#include "../../../src/baselines/izzo_lean.hpp"
#include "gooding_tlamb.hpp"
using clk=std::chrono::steady_clock;
int main(int argc,char**argv){std::mt19937_64 g(1);std::uniform_real_distribution<double>U(0,1);int n=1000000;
 double xlo=atof(argv[1]),xhi=atof(argv[2]);
 std::vector<double> L(n),X(n),S(n);for(int i=0;i<n;i++){double sg=0.1+0.9*U(g);S[i]=sg*sg;L[i]=(U(g)<.5?-1:1)*std::sqrt(1-S[i]);X[i]=xlo+(xhi-xlo)*U(g);}
 double sink=0;auto run=[&](auto f,const char*nm){double best=1e9;for(int rep=0;rep<5;rep++){auto t0=clk::now();for(int i=0;i<n;i++)sink+=f(i);best=std::min(best,std::chrono::duration<double,std::nano>(clk::now()-t0).count()/n);}printf("  %-14s %5.1f ns\n",nm,best);};
 run([&](int i){glam::LamCtx k{L[i],L[i]*L[i],L[i]*L[i]*L[i],S[i]};return glam::tof(k,X[i]);},"this work");
 run([&](int i){izzo_lean::Ctx c{L[i]};return izzo_lean::x2tof(c,X[i],0);},"Izzo 2015");
 run([&](int i){return gooding_port::tlamb(0,L[i],S[i],X[i]);},"Gooding 1990");
 fprintf(stderr,"%g\n",sink);}
