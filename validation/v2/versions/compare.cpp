#include <cstdio>
#include <cstdint>
#include <vector>
#include <random>
#include <cmath>
#include <chrono>
#include <cstring>
#include <algorithm>
typedef double Fn(const double*,const double*,const double*,int64_t,double*,int,int);
#define X(n) extern "C" Fn n;
LIST
#undef X
struct E{const char*n;Fn*f;}; static E L[]={
#define X(n) {#n,n},
LIST
};
int main(){const int S=sizeof L/sizeof*L;const int64_t n=50000;std::mt19937_64 g(7);std::normal_distribution<double>N;std::uniform_real_distribution<double>U;double k=0;
 for(int w=0;w<5;++w){const char*nm[]={"main-like","fast","long","M=1","M=20"};int M=w==3?1:w==4?20:0;std::vector<double>A(3*n),B(3*n),T(n),O(6*n);
 for(int64_t i=0;i<n;++i){double a=0,b=0;for(int j=0;j<3;++j){A[3*i+j]=N(g);B[3*i+j]=N(g);a+=A[3*i+j]*A[3*i+j];b+=B[3*i+j]*B[3*i+j];}double r=std::exp(1.4*(2*U(g)-1));for(int j=0;j<3;++j){A[3*i+j]/=std::sqrt(a);B[3*i+j]*=r/std::sqrt(b);}
  double s=1+r,t=std::sqrt(s*s*s/8);T[i]=w==0?t*std::exp(3*U(g)-1):w==1?t*std::exp(-3*U(g)-1):w==2?t*std::exp(3+4*U(g)):t*6.4*(M+1)*(1+U(g));}
 std::vector<double>m(2*S,1e9);uint64_t h[64]={};for(int r=0;r<15;++r)for(int q=0;q<2*S;++q){auto t0=std::chrono::steady_clock::now();k+=L[q%S].f(A.data(),B.data(),T.data(),n,O.data(),M,q<S);double d=std::chrono::duration<double,std::nano>(std::chrono::steady_clock::now()-t0).count()/n;m[q]=std::min(m[q],d);if(!r){uint64_t x=0,y;for(double o:O){std::memcpy(&y,&o,8);x=x*1099511628211ull+y;}h[q]=x;}}
 printf("%-10s single",nm[w]);for(int q=0;q<S;++q)printf(" %s=%.1f",L[q].n,m[q]);printf("  batch");for(int q=S;q<2*S;++q)printf(" %s=%.1f",L[q-S].n,m[q]);
 bool same=true;for(int q=1;q<2*S;++q)if(L[q%S].n[1]!='1'&&h[q]!=h[1])same=false;printf("  2.0 bits all equal: %s\n",same?"yes":"NO");}
 return k==1.5;}
