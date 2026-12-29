// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// One table for every M >= M0: the cells of gen_multi.cpp with coefficients that are Chebyshev series in 1/M on [0, 1/M0].
#include "multi_ld.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
#include <thread>
#include <atomic>
#include <tuple>
#include <cstdint>
#include <string>
#include <algorithm>
constexpr int N=16;static R node[N],Tc[N][N];static std::vector<int> cnt,Ms;static double tol;static int R0,NB,V0,NV; // lambda bins per sign, v bins (powers of 2)
static R plog(R v){int e;R m=frexpl(v,&e);return (R)(e-1)+2*m-1;}
static R lamE(int k){if(k==0)return -1;if(k==2*NB)return 1;if(k==NB)return 0;int q=k<NB?k:2*NB-k;R w=R0+q/4.L,lo=0,hi=1;for(int i=0;i<120;++i){R l=.5L*(lo+hi);if(plog((1-l)*(1+l))-plog(l*l)>w)lo=l;else hi=l;}return k<NB?-lo:lo;}
static R vE(int k){return (R)k/NV;}
static R p2v(R p){R u=(1-p)*(1+p);return (p<0?-1:1)*sqrtl(1-u*sqrtl(u));}
struct Key{int a,b,c,d;bool operator<(const Key&o)const{return std::tie(a,b,c,d)<std::tie(o.a,o.b,o.c,o.d);}};struct Val{int kind;double bad;int n;};
static int LL,LV;
struct Br{int sg;std::map<Key,Val> m;
 double tail(R a,R b,R v0,R v1,int M,double&dir){R tl=0,tv=0;R v[N][N],w[N][N];for(int i=0;i<N;++i){R l=.5L*(a+b)+.5L*(b-a)*node[i],s2=(1-l)*(1+l);MinL q=M?minm(l,s2,M):MinL{0,1};for(int j=0;j<N;++j){R hh=sg*(.5L*(v0+v1)+.5L*(v1-v0)*node[j]);v[i][j]=invh(l,s2,M,q,hh);}}
  for(int i=0;i<N;++i)for(int j=0;j<N;++j){R s=0;for(int k=0;k<N;++k)s+=v[i][k]*Tc[j][k];w[i][j]=s*(j?2:1)/N;}
  R t=0;for(int j=0;j<N;++j)for(int i=0;i<N;++i){int bl=j/4;if(bl<(int)cnt.size()&&i<cnt[bl])continue;R s=0;for(int k=0;k<N;++k)s+=w[k][j]*Tc[i][k];R z=fabsl(s)*(i?2.L:1.L)/N;t+=z;(i>=(bl<(int)cnt.size()?4*(cnt[0]/4)*(cnt[bl]>0)*1.0*cnt[bl]/cnt[0]:0)&&i>=j?tl:tv)+=z;}dir=(double)(tl-tv);return t;}
 Val cost(Key k){int w=2*NB>>k.a,h=NV>>k.c;R a=lamE(k.b*w),b=lamE((k.b+1)*w),v0=vE(k.d*h),v1=vE((k.d+1)*h);Val r;static const double LMAX=getenv("LMAX")?atof(getenv("LMAX")):1;if(a>=LMAX-1e-9||b<=-LMAX+1e-9)return m[k]={3,0,0};double area=(double)(b-a)*(double)(v1-v0),dir=0;bool ok=true;for(int M:Ms)if(!(tail(a,b,v0,v1,M,dir)<tol)){ok=false;break;}
  if(ok)r={0,0,1};else if(k.a>=LL&&k.c>=LV)r={3,area,0};else{bool lam=k.c>=LV||(k.a<LL&&dir>0);Val p,q;if(lam){p=cost({k.a+1,2*k.b,k.c,k.d});q=cost({k.a+1,2*k.b+1,k.c,k.d});r={1,p.bad+q.bad,p.n+q.n};}else{p=cost({k.a,k.b,k.c+1,2*k.d});q=cost({k.a,k.b,k.c+1,2*k.d+1});r={2,p.bad+q.bad,p.n+q.n};}}return m[k]=r;}
 void walk(Key k){Val v=m[k];if(v.kind==1){walk({k.a+1,2*k.b,k.c,k.d});walk({k.a+1,2*k.b+1,k.c,k.d});}else if(v.kind==2){walk({k.a,k.b,k.c+1,2*k.d});walk({k.a,k.b,k.c+1,2*k.d+1});}else if(v.kind==3){int w=2*NB>>k.a,h=NV>>k.c;printf(" hole lam %.3f..%.3f v %.3f..%.3f\n",(double)lamE(k.b*w),(double)lamE((k.b+1)*w),(double)vE(k.d*h),(double)vE((k.d+1)*h));}}};

// usage: LMAX=0.985 gen_shared m3up.bin 1.7e-16 12,8,4 3 14 32 3e-17
static R mono[N][N];constexpr int KM=20;
int main(int c,char**v){tol=atof(v[2]);std::string cs=v[3];for(char*p=strtok(v[3],",");p;p=strtok(0,","))cnt.push_back(atoi(p));int M0=atoi(v[4]),K=atoi(v[5]);NV=atoi(v[6]);double thr=atof(v[7]);Ms={M0,1000};R0=-8;NB=64;LL=log2(2*NB);LV=log2(NV);
 for(int k=0;k<N;++k)node[k]=cosl(PI_*(k+.5L)/N);for(int j=0;j<N;++j)for(int k=0;k<N;++k)Tc[j][k]=cosl(j*PI_*(k+.5L)/N);
 mono[0][0]=mono[1][1]=1;for(int k=2;k<N;++k)for(int j=0;j<=k;++j)mono[k][j]=(j?2*mono[k-1][j-1]:0)-mono[k-2][j];
 R cx[KM][KM],Mn[KM];for(int m=0;m<K;++m){Mn[m]=2*M0/(1+cosl(PI_*(m+.5L)/K));for(int x=0;x<K;++x)cx[m][x]=cosl(m*PI_*(x+.5L)/K)*(m?2:1)/K;}
 std::vector<std::pair<Br,Key>> t;for(int s:{-1,1})for(int i=0;i<16;++i)t.push_back({Br{s},Key{4,i,0,0}});std::atomic<int> nx{0};auto par=[&](auto f){nx=0;std::vector<std::thread> th;for(int i=0;i<6;++i)th.emplace_back(f);for(auto&q:th)q.join();};
 par([&]{for(;;){int k=nx++;if(k>=(int)t.size())break;t[k].first.cost(t[k].second);}});
 struct Ce{int sg;Key k;std::vector<double> d;std::vector<uint8_t> sh;double h[4];};std::vector<Ce> cells;std::vector<uint16_t> idx(4*NB*NV,0xFFFF);
 for(auto&[br,root]:t){std::vector<Key> st{root};while(!st.empty()){Key k=st.back();st.pop_back();Val z=br.m[k];if(z.kind==1){st.push_back({k.a+1,2*k.b,k.c,k.d});st.push_back({k.a+1,2*k.b+1,k.c,k.d});}else if(z.kind==2){st.push_back({k.a,k.b,k.c+1,2*k.d});st.push_back({k.a,k.b,k.c+1,2*k.d+1});}
   else if(z.kind==0){int w=2*NB>>k.a,h=NV>>k.c;for(int i=0;i<w;++i)for(int j=0;j<h;++j)idx[((br.sg>0?2*NB:0)+k.b*w+i)*NV+k.d*h+j]=cells.size();cells.push_back({br.sg,k,{},{},{}});}}}
 par([&]{static thread_local R f[KM][N][N],g[KM][N][N],u[KM][N][N];for(;;){int q=nx++;if(q>=(int)cells.size())break;auto&ce=cells[q];Key k=ce.k;int w=2*NB>>k.a,h=NV>>k.c;R a=lamE(k.b*w),b=lamE((k.b+1)*w),v0=vE(k.d*h),v1=vE((k.d+1)*h);
   ce.h[0]=.5L*(a+b);ce.h[1]=2/(b-a);ce.h[2]=.5L*(v0+v1);ce.h[3]=2/(v1-v0);
   for(int m=0;m<K;++m)for(int i=0;i<N;++i){R l=.5L*(a+b)+.5L*(b-a)*node[i],s2=(1-l)*(1+l);MinL z=minm(l,s2,Mn[m]);for(int j=0;j<N;++j)f[m][i][j]=invh(l,s2,Mn[m],z,ce.sg*(.5L*(v0+v1)+.5L*(v1-v0)*node[j]));}
   for(int m=0;m<K;++m)for(int i=0;i<N;++i)for(int j=0;j<N;++j){R s=0;for(int z=0;z<N;++z)s+=f[m][i][z]*Tc[j][z];g[m][i][j]=s*(j?2:1)/N;}
   for(int m=0;m<K;++m)for(int i=0;i<N;++i)for(int j=0;j<N;++j){R s=0;for(int y=0;y<N;++y)s+=g[m][y][j]*Tc[i][y];u[m][i][j]=s*(i?2:1)/N;}
   for(int m=0;m<K;++m){R C[N][N]={};for(int B=0;B<(int)cnt.size();++B){int need=0;for(int i=0;i<cnt[B];++i)for(int j=4*B;j<4*B+4;++j){R s=0;for(int x=0;x<K;++x)s+=u[x][i][j]*cx[m][x];C[i][j]=s;if(fabsl(s)>thr)need=i+1;}need=(need+3)/4*4;for(int i=need;i<N;++i)for(int j=4*B;j<4*B+4;++j)C[i][j]=0;ce.sh.push_back(need);}
     // the h conversion mixes blocks downwards: a lower block needs at least the lambda count of the ones above it
     uint8_t*sh=&ce.sh[m*cnt.size()];for(int B=(int)cnt.size()-2;B>=0;--B)sh[B]=std::max(sh[B],sh[B+1]);
     for(int B=0;B<(int)cnt.size();++B)for(int i=0;i<sh[B];++i)for(int j=4*B;j<4*B+4;++j){R s=0;for(int p=i;p<N;++p)for(int r=j;r<N;++r)s+=C[p][r]*mono[p][i]*mono[r][j];ce.d.push_back(s);}}}});
 // The cost function judged the cells by their tails at two values of M. Compare each finished cell with the true x between its nodes
 // at more of them, and leave the cells that miss to the iterative solver.
 std::vector<double> miss(cells.size());
 par([&]{for(;;){int q=nx++;if(q>=(int)cells.size())break;auto&ce=cells[q];double w=0;for(double M:{3.,4.,5.,7.,11.,17.,40.,300.,1e4,1e6}){R P[KM],e=2*M0/M-1;P[0]=1;P[1]=e;for(int m=2;m<K;++m)P[m]=2*e*P[m-1]-P[m-2];
   for(int i=0;i<=8;++i){R ta=-1+.249L*i+.004L,l=ce.h[0]+ta/ce.h[1],s2=(1-l)*(1+l);if(1-fabsl(l)<1e-9L)continue;MinL z=minm(l,s2,M);for(int j=0;j<=8;++j){R tt=-1+.249L*j+.004L,h=ce.h[2]+tt/ce.h[3],v=0;if(1-h<1e-6L)continue;const double*d=ce.d.data();
     for(int m=0;m<K;++m){R u=0,t4=1;for(size_t B=0;B<cnt.size();++B){int n=ce.sh[m*cnt.size()+B];R r=0;for(int j2=3;j2>=0;--j2){R y=0;for(int i2=n-1;i2>=0;--i2)y=y*ta+d[4*i2+j2];r=r*tt+y;}u+=r*t4;t4*=tt*tt*tt*tt;d+=4*n;}v+=u*P[m];}
     w=std::max(w,(double)fabsl(v-invh(l,s2,M,z,ce.sg*h)));}}}miss[q]=w;}});
 {const double LIM=5e-16;std::vector<double> o=miss;std::sort(o.begin(),o.end());printf("cell errors: median %.1e, 90%% %.1e, 98%% %.1e, max %.1e\n",o[o.size()/2],o[o.size()*9/10],o[o.size()*49/50],o.back());int nb=0;size_t bins=0;
  for(auto&x:idx)if(x!=0xFFFF&&miss[x]>LIM){x=0xFFFF;++bins;}for(size_t q=0;q<cells.size();++q)if(miss[q]>LIM){++nb;if(getenv("SHOW"))printf("  dropped: branch %d lam %.4f +- %.4f h %.3f +- %.3f error %.1e\n",cells[q].sg,cells[q].h[0],1/cells[q].h[1],cells[q].h[2],1/cells[q].h[3],miss[q]);}
  printf("%d cells dropped, %.2f%% of the bins\n",nb,100.*bins/idx.size());
  // take them out; the file holds a multiple of 4 cells, which aligns the coefficients that follow the byte counts
  std::vector<uint16_t> to(cells.size(),0xFFFF);std::vector<decltype(cells)::value_type> kept;int extra=(4-(int)(cells.size()-nb)%4)%4;
  for(size_t q=0;q<cells.size();++q)if(miss[q]<=LIM||extra-->0){to[q]=(uint16_t)kept.size();kept.push_back(cells[q]);}
  for(auto&x:idx)if(x!=0xFFFF)x=to[x];cells.swap(kept);}
 // mu Tm(lambda, 1/mu): 10 lambda coefficients x K per lambda bin
 std::vector<double> tm;double worst=0;for(int q=0;q<2*NB;++q){R a=lamE(q),b=lamE(q+1),f[KM][N],C[KM][N];for(int m=0;m<K;++m)for(int i=0;i<N;++i){R l=.5L*(a+b)+.5L*(b-a)*node[i];f[m][i]=minm(l,(1-l)*(1+l),Mn[m]).T/Mn[m];}
   double tail=0;for(int m=0;m<K;++m)for(int i=0;i<N;++i){R s=0;for(int x=0;x<K;++x)for(int p=0;p<N;++p)s+=f[x][p]*Tc[i][p]*cx[m][x];C[m][i]=s*(i?2.L:1.L)/N;if(i>=10)tail+=fabsl(C[m][i])/PI_;}
   bool good=tail<1.5e-16;if(good)worst=std::max(worst,tail);else printf("[Tm bin %d lam %.4f %.1e] ",q,(double)a,tail);size_t at=tm.size();tm.push_back((double)(.5L*(a+b)));tm.push_back(2/(b-a));for(int m=0;m<K;++m)for(int i=0;i<10;++i){R s=0;for(int p=i;p<10;++p)s+=C[m][p]*mono[p][i];tm.push_back(s);}
   // the lambda tail says nothing about the series in 1/M: compare the finished entry with the true minimum time, and mark it unusable (NaN) if it is off
   double off=0;for(double M:{3.,4.,5.,6.,8.,11.,17.,33.,100.,1000.,1e5})for(int j=0;j<=12&&good;++j){R l=a+(b-a)*(j+.01L)/12.02L,y=(l-tm[at])*tm[at+1],e=2*M0/M-1,P[KM],v=0;if(1-fabsl(l)<1e-9L)continue;P[0]=1;P[1]=e;for(int m=2;m<K;++m)P[m]=2*e*P[m-1]-P[m-2];
     for(int m=0;m<K;++m){R u=0;for(int i=9;i>=0;--i)u=u*y+tm[at+2+10*m+i];v+=u*P[m];}off=std::max(off,(double)fabsl(v*M/minm(l,(1-l)*(1+l),M).T-1));}
   if(good&&off>3e-16)printf("[Tm bin %d lam %.4f..%.4f off by %.1e] ",q,(double)a,(double)b,off);if(!good||off>3e-16)tm[at]=NAN;}
 size_t nd=0;std::vector<double> per(K);for(auto&ce:cells){nd+=ce.d.size();for(int m=0;m<K;++m)for(size_t B=0;B<cnt.size();++B)per[m]+=4*ce.sh[m*cnt.size()+B];}int hole=0;for(auto q:idx)hole+=q==0xFFFF;
 printf("M>=%d K %d: %zu cells, %.2f MB, Tm %.0f KB, holes %.1f%% of bins; per 1/M power:",M0,K,cells.size(),nd*8/1048576.,tm.size()*8/1024.,100.*hole/idx.size());for(int m=0;m<K;++m)printf(" %.0f",per[m]/cells.size());puts("");
 FILE*f=fopen(v[1],"wb");int hd[8]={(int)cells.size(),(int)cnt.size(),R0,NB,NV,K,M0,0};fwrite(hd,4,8,f);fwrite(idx.data(),2,idx.size(),f);fwrite(tm.data(),8,tm.size(),f);for(auto&ce:cells)fwrite(ce.h,8,4,f);for(auto&ce:cells)fwrite(ce.sh.data(),1,ce.sh.size(),f);for(auto&ce:cells)fwrite(ce.d.data(),8,ce.d.size(),f);fclose(f);}
