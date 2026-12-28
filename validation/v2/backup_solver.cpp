// How far the safeguarded (backup) solver is from the exact roots, against error_estimate, by chord length. The solver is
// called directly: solve() uses it only for what the kernel leaves open, and in builds without hardware FMA.
// Reference: the same root polished with a double-double residual (nearmin.hpp). Ellipses only.
//   c++ -std=c++17 -O2 -Iinclude validation/v2/backup_solver.cpp -o build/backup_solver        (add -DGLAM_NO_HW_FMA -ffp-contract=off)
//   build/backup_solver <problems> <log10 chord from> <to> <0: M >= 1, 1: M = 0>
#include <glam/lambert.hpp>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <thread>
#include <vector>
using namespace glam;
// polish x with double-double residuals, return correction as well
static double polish(const Geom&g,const LamCtx&k,const dd::Problem&p,double x,double&d){ d=0; for(int i=0;i<4;i++){TD t=tof_derivs(g,k,x); double f=(p.tof(x)-p.T).h; double dx=f/t.DT; if(!std::isfinite(dx))break; double xn=x-dx; d=(x-xn)-dx; x=xn;} return x;}
struct R{long n=0,bad=0,badfast=0;double mr=0,me=0;double y[7];int M,br;double sig2,x;};
int main(int c,char**v){ if(c<5)return 2; long N=atol(v[1]); double lo=atof(v[2]),hi=atof(v[3]); int zero=atoi(v[4]);
 const int nt=6; std::vector<std::vector<R>> res(nt,std::vector<R>(12)); std::vector<std::thread> th;
 for(int t=0;t<nt;t++)th.emplace_back([&,t]{ std::mt19937_64 e(100+t); std::uniform_real_distribution<double>U(0,1); std::normal_distribution<double>G;
  for(long i=0;i<N/nt;i++){ double q=lo+(hi-lo)*U(e),ch=std::pow(10,q); double r1[3],r2[3],w[3]; double n=0,m=0; for(int j=0;j<3;j++){r1[j]=G(e);w[j]=G(e);n+=r1[j]*r1[j];m+=w[j]*w[j];} for(int j=0;j<3;j++){r1[j]/=std::sqrt(n);r2[j]=r1[j]+ch*w[j]/std::sqrt(m);}
   int M=zero?0:(U(e)<.5?1:(int)std::pow(10,3*U(e))); double T=zero?std::pow(10,-1.5+3*U(e)):(M*kPi)*(1+std::pow(10,-4+5*U(e)));
   Geom g; if(!make_geom(r1,r2,1.0,1.0,false,g))continue; double tof=T/g.T; if(!make_geom(r1,r2,tof,1.0,false,g))continue;
   double x[2]; int nb; if(zero){if(solve0_x(g,x[0])<0)continue;nb=1;} else {if(solveM_x(g,M,x[0],x[1])!=2)continue;nb=2;}
   LamCtx k{g.lambda,g.l2,g.l3,g.sig2};k.Mpi=M*kPi; dd::Problem p(r1,r2,tof,1.0,g.lambda,M);
   for(int b=0;b<nb;b++){ if(std::fabs(x[b])>=1)continue; double d; double xr=polish(g,k,p,x[b],d); double a1[3],a2[3],b1[3],b2[3]; velocities(g,x[b],a1,a2); velocities(g,xr,b1,b2);
     double er=0; for(int h=0;h<2;h++){double*A=h?a2:a1,*B=h?b2:b1;double s=0,z=0;for(int j=0;j<3;j++){s+=(A[j]-B[j])*(A[j]-B[j]);z+=B[j]*B[j];}er=std::max(er,std::sqrt(s/z));}
     Options o;o.revolutions=M;o.branch=b?Branch::long_period:Branch::short_period; double es=error_estimate({r1[0],r1[1],r1[2]},{r2[0],r2[1],r2[2]},tof,1.0,o);
     R&Q=res[t][(int)((q-lo)/(hi-lo)*11.999)]; Q.n++; double rt=er/es; if(rt>1){Q.bad++;} Q.me=std::max(Q.me,er); if(rt>Q.mr){Q.mr=rt;for(int j=0;j<3;j++){Q.y[j]=r1[j];Q.y[3+j]=r2[j];}Q.y[6]=tof;Q.M=M;Q.br=b;Q.sig2=g.sig2;Q.x=xr;} } } });
 for(auto&t:th)t.join();
 for(int b=0;b<12;b++){R a; for(int t=0;t<nt;t++){R&q=res[t][b];a.n+=q.n;a.bad+=q.bad;a.me=std::max(a.me,q.me);if(q.mr>a.mr){a.mr=q.mr;for(int j=0;j<7;j++)a.y[j]=q.y[j];a.M=q.M;a.br=q.br;a.sig2=q.sig2;a.x=q.x;}}
  printf("chord 1e%+.2f  answers %7ld  above the estimate %4ld (%.3f%%)  largest ratio %6.2f  largest error %.1e\n",lo+(hi-lo)*(b+.5)/12,a.n,a.bad,100.*a.bad/std::max(1L,a.n),a.mr,a.me);}

}
