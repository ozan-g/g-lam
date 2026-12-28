// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Accuracy of the public C++ API on reference sets, single calls against batches bit for bit.
//   accuracy <set>...     reads <set>.bin, <set>.ref.bin, <set>.cond.bin (docs/reproducing.md)
#include <glam/lambert.hpp>
#include <cstdio>
#include <string>
#include <cstdlib>
typedef std::vector<double> V; static V L(std::string p,int64_t&n){FILE*f=fopen(p.c_str(),"rb");if(!f){n=0;return {};}(void)!fread(&n,8,1,f);fseek(f,0,2);long z=ftell(f);fseek(f,8,0);V v((z-8)/8);(void)!fread(v.data(),8,v.size(),f);fclose(f);return v;}
static double rel(const double*a,const double*b){return std::hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2])/std::hypot(b[0],b[1],b[2]);}
int main(int c,char**v){ FILE*df=getenv("DUMP")?fopen(getenv("DUMP"),"wb"):nullptr; for(int a=1;a<c;++a){int64_t n,m;std::string b=v[a];V d=L(b+".bin",n);int w=d.size()/n,R=w==9?14:7;V r=L(b+".ref.bin",m),k=L(b+".cond.bin",m);
 std::vector<double>e; long f8=0,f10=0,ex=0,bad=0,bitdiff=0;
 V r1(3*n),r2(3*n),t(n),b1(3*n),b2(3*n);for(int64_t i=0;i<n;++i){for(int q=0;q<3;++q){r1[3*i+q]=d[w*i+q];r2[3*i+q]=d[w*i+3+q];}t[i]=d[w*i+6];}
 for(int br=-1;br<=(w==9?1:-1);br+=2){ V s1(3*n),s2(3*n);std::vector<glam::Status>st(n),sb(n);
  glam::Options o;o.branch=(glam::Branch)br;
  for(int64_t i=0;i<n;++i){o.revolutions=w==9?(int)d[w*i+8]:0;st[i]=glam::solve(&r1[3*i],&r2[3*i],t[i],1.,o,&s1[3*i],&s2[3*i]);}
  for(int64_t i=0;i<n;){int64_t j=i;int M=w==9?(int)d[w*i+8]:0;while(j<n&&(w==9?(int)d[w*j+8]:0)==M)++j;o.revolutions=M;glam::solve_batch(j-i,&r1[3*i],&r2[3*i],&t[i],1.,o,&b1[3*i],&b2[3*i],&sb[i],1);i=j;}
  for(int64_t i=0;i<n;++i){bitdiff+=st[i]!=sb[i]||(st[i]==glam::Status::ok&&(memcmp(&s1[3*i],&b1[3*i],24)||memcmp(&s2[3*i],&b2[3*i],24)));
   const double*q=&r[R*i];bool has=w==8||q[0]>0,ok=st[i]==glam::Status::ok; if(st[i]!=glam::Status::ok&&st[i]!=glam::Status::no_solution)++bad; if(ok!=has){++ex;continue;}if(!has)continue;const double*z=w==8?q:q+1+(br<0?0:6);double er=std::max(rel(&s1[3*i],z),rel(&s2[3*i],z+3));e.push_back(er);f8+=!(er<1e-8);f10+=!(er<=std::max(1e-8,10*k[i]));}
  if(df){fwrite(s1.data(),8,3*n,df);fwrite(s2.data(),8,3*n,df);} }
 std::sort(e.begin(),e.end());size_t z=e.size();printf("%-20s med %.1e p999 %.1e max %.1e >1e-8 %ld fail %ld exist %ld bad %ld batch!=single %ld /%zu\n",b.substr(b.rfind('/')+1).c_str(),z?e[z/2]:0,z?e[(size_t)(z*.999)]:0,z?e.back():0,f8,f10,ex,bad,bitdiff,z);fflush(stdout);}
 if(df)fclose(df);}
