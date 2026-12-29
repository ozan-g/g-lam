// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// Direct table x(lambda, T), zero revolutions. Cells are unions of index bins: T by exponent and 3 fraction bits, lambda by sign and
// the exponent and 2 fraction bits of r = sigma^2/lambda^2, which resolves both lambda -> 0 and |lambda| -> 1.
// usage: gen_zero zero.bin 2e-16 12,8,4 -16 21 -14 18     (tolerance, lambda powers per block of T, octaves of T, octaves of r)
#include "tof_ld.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <map>
#include <vector>
#include <thread>
#include <atomic>
#include <tuple>
constexpr int N=16,TS=3,RS=2; static R node[N],Tc[N][N],mono[N][N];
static std::vector<int> cnt; static double tol; static int R0,R1,NB; // r in [2^R0,2^R1)
static R lamEdge(int k){ // signed ordering: 0..NB-1 negative (-1 -> 0), NB..2NB-1 positive (0 -> 1); edge k in 0..2NB
  if(k==0)return -1; if(k==2*NB)return 1; if(k==NB)return 0; int q=k<NB?k:2*NB-k; // key = plog(sigma^2) - plog(lambda^2) with plog(m 2^e) = e + m - 1, i.e. a difference of the bit patterns
  auto plog=[](R v){int e;R m=frexpl(v,&e);return (R)(e-1)+2*m-1;};R want=R0+q/4.L,lo=0,hi=1;for(int i=0;i<200;++i){R l=.5L*(lo+hi),d=plog((1-l)*(1+l))-plog(l*l);if(d>want)lo=l;else hi=l;}R l=.5L*(lo+hi); return k<NB?-l:l;}
struct Fit{R c[N][N];R tail;};
static void fit(R a,R b,R t0,R t1,int base,Fit&f){R v[N][N],w[N][N],mn=1e30L;
  for(int i=0;i<N;++i)for(int j=0;j<N;++j){R l=.5L*(a+b)+.5L*(b-a)*node[i],T=.5L*(t0+t1)+.5L*(t1-t0)*node[j],s2=(1-l)*(1+l),x=invx(l,s2,T);
    v[i][j]=T*x-(base?s2:0);mn=std::min(mn,std::max(T,T*fabsl(x)));}
  for(int i=0;i<N;++i)for(int j=0;j<N;++j){R s=0;for(int k=0;k<N;++k)s+=v[i][k]*Tc[j][k];w[i][j]=s*(j?2:1)/N;}
  R t=0;for(int j=0;j<N;++j)for(int i=0;i<N;++i){R s=0;for(int k=0;k<N;++k)s+=w[k][j]*Tc[i][k];s*=(i?2.L:1.L)/N;int bl=j/4,m=bl<(int)cnt.size()?cnt[bl]:0;if(i<m)f.c[i][j]=s;else{f.c[i][j]=0;t+=fabsl(s);}}
  f.tail=t/mn;}
constexpr int TC=-8; static std::vector<int> capOf; // positive-side bins (0..NB-1 from lambda = 0 up) -> cap cell or -1
struct Cap{int a,w;std::vector<double> C;}; static std::vector<Cap> caps;
static bool capfit(int q,int w,int nc,Cap&o){const R a=lamEdge(NB+q),b=lamEdge(NB+q+w),T1=ldexpl(1,TC),t0=.15L*T1;constexpr int K=4;R c[N][K];
  auto g=[&](R l,R T){R s2=(1-l)*(1+l);return (invx(l,s2,T)-s2/T)/T;};
  R tn[K];for(int j=0;j<K;++j)tn[j]=.5L*(t0+T1)+.5L*(T1-t0)*cosl(PI_*(j+.5L)/K);const R tc=.5L*T1,th=2/T1;
  for(int i=0;i<N;++i){R l=.5L*(a+b)+.5L*(b-a)*node[i],A[K][K+1];for(int j=0;j<K;++j){R z=(tn[j]-tc)*th,p=1;for(int k=0;k<K;++k){A[j][k]=p;p*=z;}A[j][K]=g(l,tn[j]);}
    for(int p=0;p<K;++p){int m=p;for(int j=p;j<K;++j)if(fabsl(A[j][p])>fabsl(A[m][p]))m=j;for(int k=0;k<=K;++k)std::swap(A[p][k],A[m][k]);for(int j=0;j<K;++j)if(j!=p){R f=A[j][p]/A[p][p];for(int k=p;k<=K;++k)A[j][k]-=f*A[p][k];}}
    for(int k=0;k<K;++k)c[i][k]=A[k][K]/A[k][k];}
  R d[N][K];for(int k=0;k<K;++k)for(int i=0;i<N;++i){R s=0;for(int p=0;p<N;++p)s+=c[p][k]*Tc[i][p];d[i][k]=i<cnt[0]?s*(i?2.L:1.L)/N:0;}
  R mc[N][K];for(int k=0;k<K;++k)for(int i=0;i<N;++i){R s=0;for(int p=i;p<N;++p)s+=d[p][k]*mono[p][i];mc[i][k]=s;}
  for(R u:{-.99L,-.7L,-.33L,.05L,.41L,.8L,.995L})for(R T:{T1,.8L*T1,.5L*T1,.3L*T1,.1L*T1,.02L*T1,.001L*T1}){R l=.5L*(a+b)+.5L*(b-a)*u,s2=(1-l)*(1+l),z=(T-tc)*th,s=0;for(int k=K-1;k>=0;--k){R q=0;for(int i=N-1;i>=0;--i)q=q*u+mc[i][k];s=s*z+q;}
    R X=invx(l,s2,T),e=fabsl(s2/T+T*s-X)/std::max(1.L,fabsl(X));if(!(e<.7L*tol))return false;}
  o.a=q;o.w=w;o.C.assign(8+nc,0.);o.C[0]=.5L*(a+b);o.C[1]=2/(b-a);o.C[2]=tc;o.C[3]=th;o.C[4]=1;o.C[5]=1;o.C[6]=0;o.C[7]=0;for(int i=0;i<cnt[0];++i)for(int k=0;k<K;++k)o.C[8+4*i+k]=mc[i][k];return true;}
static void capsearch(int q,int w,int nc){Cap o;if(capfit(q,w,nc,o)){for(int i=0;i<w;++i)capOf[q+i]=(int)caps.size();caps.push_back(o);return;}if(w>1){capsearch(q,w/2,nc);capsearch(q+w/2,w/2,nc);}}
struct Key{int tl,ti,ll,li;bool operator<(const Key&o)const{return std::tie(tl,ti,ll,li)<std::tie(o.tl,o.ti,o.ll,o.li);}};
struct Val{int kind;double bad;int n;}; // kind 0 cell, 1 split lambda, 2 split T, 3 hole
struct Oct{int e,L;std::map<Key,Val> m;
 void rect(Key k,R&a,R&b,R&t0,R&t1){int w=2*NB>>k.ll;a=lamEdge(k.li*w);b=lamEdge((k.li+1)*w);R h=1.L/(1<<k.tl);t0=ldexpl(1+k.ti*h,e);t1=ldexpl(1+(k.ti+1)*h,e);}
 Val cost(Key k){auto it=m.find(k);if(it!=m.end())return it->second;R a,b,t0,t1;rect(k,a,b,t0,t1);Val r;Fit f;double area=(double)(b-a)/(1<<k.tl);
  int w0=2*NB>>k.ll,q0=k.li*w0-NB;bool cov=e<TC&&q0>=0;for(int i=0;cov&&i<w0;++i)cov=capOf[q0+i]>=0;if(cov)return m[k]={4,0,0};
  if(k.ll>=1&&(fit(a,b,t0,t1,a>=0,f),f.tail<tol))r={0,0,1};
  else if(k.tl>=TS&&k.ll>=L)r={3,area,0};
  else{r={3,1e9,1<<30};if(k.ll<L){Val p=cost({k.tl,k.ti,k.ll+1,2*k.li}),q=cost({k.tl,k.ti,k.ll+1,2*k.li+1});r={1,p.bad+q.bad,p.n+q.n};}
   if(k.tl<TS){Val p=cost({k.tl+1,2*k.ti,k.ll,k.li}),q=cost({k.tl+1,2*k.ti+1,k.ll,k.li});Val z={2,p.bad+q.bad,p.n+q.n};if(z.bad<r.bad-1e-15||(z.bad<r.bad+1e-15&&z.n<r.n))r=z;}}
  return m[k]=r;}
 template<class F>void walk(Key k,F f){Val v=m[k];if(v.kind==1){walk({k.tl,k.ti,k.ll+1,2*k.li},f);walk({k.tl,k.ti,k.ll+1,2*k.li+1},f);}else if(v.kind==2){walk({k.tl+1,2*k.ti,k.ll,k.li},f);walk({k.tl+1,2*k.ti+1,k.ll,k.li},f);}else f(k,v);}};
int main(int c,char**v){tol=atof(v[2]);for(char*p=strtok(v[3],",");p;p=strtok(0,","))cnt.push_back(atoi(p));int E0=atoi(v[4]),E1=atoi(v[5]);R0=atoi(v[6]);R1=atoi(v[7]);NB=(R1-R0)<<RS;int L=0;while((1<<L)<2*NB)++L;if((1<<L)!=2*NB){puts("bins must be a power of 2");return 1;}
 for(int k=0;k<N;++k)node[k]=cosl(PI_*(k+.5L)/N);for(int j=0;j<N;++j)for(int k=0;k<N;++k)Tc[j][k]=cosl(j*PI_*(k+.5L)/N);
 mono[0][0]=mono[1][1]=1;for(int k=2;k<N;++k)for(int j=0;j<=k;++j)mono[k][j]=(j?2*mono[k-1][j-1]:0)-mono[k-2][j];
 int nc0=0;for(int q:cnt)nc0+=4*q;capOf.assign(NB,-1);capsearch(0,NB,nc0);{int u=0;while(u<NB&&capOf[u]<0)++u;printf("short-flight cells %zu, lambda from %.4f\n",caps.size(),(double)lamEdge(NB+u));}
 std::vector<Oct> o(E1-E0);std::atomic<int> nx{0};std::vector<std::thread> th;int order[64];for(int i=0;i<E1-E0;++i)order[i]=i;
 for(int i=0;i<6;++i)th.emplace_back([&]{for(;;){int k=nx++;if(k>=E1-E0)break;o[k].e=E0+k;o[k].L=L;o[k].cost({0,0,0,0});}});for(auto&t:th)t.join();
 int nc=0;for(int q:cnt)nc+=4*q;const int W=8+nc;std::vector<double> cells;std::vector<uint16_t> idx((size_t)(E1-E0)*(1<<TS)*2*NB,0xFFFF);int n=0;for(auto&q:caps){cells.insert(cells.end(),q.C.begin(),q.C.end());for(int t=0;t<(TC-E0)<<TS;++t)for(int i=0;i<q.w;++i)idx[(size_t)t*2*NB+NB+q.a+i]=n;++n;}
 for(int k=0;k<E1-E0;++k){int n0=n;double bad=0;std::string holes;o[k].walk({0,0,0,0},[&](Key q,Val z){R a,b,t0,t1;o[k].rect(q,a,b,t0,t1);if(z.kind==3){bad+=z.bad;return;}if(z.kind==4)return;
    Fit f;fit(a,b,t0,t1,a>=0,f);std::vector<double> C(W,0.);C[0]=.5L*(a+b);C[1]=2/(b-a);C[2]=.5L*(t0+t1);C[3]=2/(t1-t0);C[4]=a>=0;C[5]=0;C[6]=1;C[7]=(double)ldexpl(1,E0);
    // cell mapping uses the rounded centre; refit not needed (relative 1e-16 shifts)
    int at=8;for(int bl=0;bl<(int)cnt.size();++bl)for(int i=0;i<cnt[bl];++i)for(int j=4*bl;j<4*bl+4;++j){R s=0;for(int p=i;p<N;++p)for(int r=j;r<N;++r)s+=f.c[p][r]*mono[p][i]*mono[r][j];C[at++]=(double)s;}
    cells.insert(cells.end(),C.begin(),C.end());int w=2*NB>>q.ll,ht=(1<<TS)>>q.tl;for(int i=0;i<w;++i)for(int j=0;j<ht;++j)idx[((size_t)(k*(1<<TS)+q.ti*ht+j))*2*NB+q.li*w+i]=n;++n;});
   printf("%d:%d/%.4f ",E0+k,n-n0,bad/2);}
 printf("\ntol %g coefs %d cells %d = %.0f KB, index %.0f KB\n",tol,nc,n,n*W*8/1024.,idx.size()*2/1024.);
 FILE*f=fopen(v[1],"wb");int h[8]={n,W,E0,E1,R0,R1,(int)cnt.size(),0};fwrite(h,4,8,f);int cc[4]={0,0,0,0};for(size_t i=0;i<cnt.size();++i)cc[i]=cnt[i];fwrite(cc,4,4,f);fwrite(idx.data(),2,idx.size(),f);fwrite(cells.data(),8,cells.size(),f);fclose(f);}
