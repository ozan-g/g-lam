// Per-call time of the public glam::solve on data/time_main.bin (results/api_overhead.txt).
// Build from the repository root: clang++ -std=c++17 -O3 -mcpu=native -Iinclude tools/bench_api_overhead.cpp
#include <glam/lambert.hpp>
#include <chrono>
#include <cstdio>
#include <vector>
#include <algorithm>
int main(){
  FILE* f=fopen("data/time_main.bin","rb"); long long n=0; fread(&n,8,1,f);
  std::vector<double> d(n*8); fread(d.data(),8,n*8,f); fclose(f);
  std::vector<double> v(6*n); glam::Options o; double best=1e99, sink=0;
  for(int rep=0;rep<15;++rep){
    auto t0=std::chrono::steady_clock::now();
    for(long long i=0;i<n;++i){ glam::solve(&d[8*i],&d[8*i+3],d[8*i+6],1.0,o,&v[6*i],&v[6*i+3]); }
    auto t1=std::chrono::steady_clock::now();
    best=std::min(best,std::chrono::duration<double,std::nano>(t1-t0).count()/n); sink+=v[0];
  }
  std::printf("%lld cases, public glam::solve: %.1f ns (min of 15)  %g\n",n,best,sink*0);
}
