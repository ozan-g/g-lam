// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Grades glam::error_estimate against the true error of glam::solve on reference sets.
//   error_estimate <set>...
#include <glam/lambert.hpp>
#include <vector>
#include <cstdio>
#include <algorithm>
#include <string>
using namespace glam;
static double n3(const double*a){return std::hypot(a[0],a[1],a[2]);}
static double rel(const double*a,const double*b){return std::hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2])/n3(b);}
int main(int c,char**v){printf("%-20s %9s | true error / estimate: %8s %8s %8s %8s  uncovered | estimate / kappa: %6s %6s %6s\n","set","solutions","median","p99","p99.99","max","p1","median","p99");
for(int a=1;a<c;++a){std::string s=v[a];int w=s.find("mrev")!=std::string::npos?9:8,rw=w==9?14:7;auto rd=[&](std::string f,int w){std::vector<double>d;FILE*F=fopen(f.c_str(),"rb");if(!F)return d;int64_t n;fread(&n,8,1,F);d.resize(n*w);fread(d.data(),8,n*w,F);fclose(F);return d;};
 auto d=rd(s+".bin",w),r=rd(s+".ref.bin",rw),k=rd(s+".cond.bin",1);size_t n=d.size()/w;std::vector<double>q,e;size_t bad=0,tot=0,step=std::max<size_t>(1,n/200000);
 for(size_t i=0;i<n;i+=step)for(int b=0;b<(w==9?2:1);++b){Options o;const double*R=&r[rw*i];if(w==9){if(!(R[0]>0))continue;o.revolutions=(int)d[w*i+8];o.branch=b?Branch::long_period:Branch::short_period;R+=1+6*b;}
  double v1[3],v2[3],J[42];if(sensitivities(&d[w*i],&d[w*i+3],d[w*i+6],1.0,o,1,v1,v2,J,nullptr)!=Status::ok){++bad;continue;}
  double u1[3],u2[3];if(solve(&d[w*i],&d[w*i+3],d[w*i+6],1.0,o,u1,u2)!=Status::ok){++bad;continue;}
  double est=error_estimate(&d[w*i],&d[w*i+3],d[w*i+6],v1,v2,J);double E=std::max(rel(u1,R),rel(u2,R+3)),m=0;for(int h=0;h<2;++h){double t=0;for(int j=0;j<7;++j){double y=std::fabs(d[w*i+j]);for(int l=0;l<3;++l){double x=J[(3*h+l)*7+j]*y;t+=x*x;}}m=std::max(m,std::sqrt(t)/n3(h?v2:v1));}
  ++tot;q.push_back(E/est);if(k.size()==n)e.push_back(est/std::max(k[i],1.1e-16));}
 std::sort(q.begin(),q.end());std::sort(e.begin(),e.end());auto P=[](std::vector<double>&x,double p){return x.empty()?NAN:x[std::min(x.size()-1,(size_t)(p*x.size()))];};size_t un=q.end()-std::upper_bound(q.begin(),q.end(),1.0);
 printf("%-20s %9zu | %31.2g %8.2g %8.2g %8.2g  %zu  (no J: %zu) | %23.2g %6.2g %6.2g\n",s.substr(s.rfind("data/")+5).c_str(),tot,P(q,.5),P(q,.99),P(q,.9999),q.back(),un,bad,P(e,.01),P(e,.5),P(e,.99));}}
