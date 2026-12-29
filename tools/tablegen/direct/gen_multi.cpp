// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// The table of one M >= 1: x(lambda, h) for both branches and Tm(lambda).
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

static R mono[N][N];
// usage: LMAX=0.985 gen_multi m1.bin 2e-16 12,8,4 1 -8 64 32     (tolerance, lambda powers per block of h, M, bins)
int main(int c,char**v){tol=atof(v[2]);std::string cs=v[3];for(char*p=strtok(v[3],",");p;p=strtok(0,","))cnt.push_back(atoi(p));int M=atoi(v[4]);Ms={M};R0=atoi(v[5]);NB=atoi(v[6]);NV=atoi(v[7]);LL=log2(2*NB);LV=log2(NV);
 for(int k=0;k<N;++k)node[k]=cosl(PI_*(k+.5L)/N);for(int j=0;j<N;++j)for(int k=0;k<N;++k)Tc[j][k]=cosl(j*PI_*(k+.5L)/N);
 mono[0][0]=mono[1][1]=1;for(int k=2;k<N;++k)for(int j=0;j<=k;++j)mono[k][j]=(j?2*mono[k-1][j-1]:0)-mono[k-2][j];
 std::vector<std::pair<Br,Key>> t;for(int s:{-1,1})for(int i=0;i<8;++i)t.push_back({Br{s},Key{3,i,0,0}});std::atomic<int> nx{0};std::vector<std::thread> th;for(int i=0;i<6;++i)th.emplace_back([&]{for(;;){int k=nx++;if(k>=(int)t.size())break;t[k].first.cost(t[k].second);}});for(auto&q:th)q.join();
 int nc=0;for(int q:cnt)nc+=4*q;const int W=8+nc;std::vector<double> cells;std::vector<uint16_t> idx(2*2*NB*NV,0xFFFF);int n=0;
 for(auto&[br,root]:t){std::vector<Key> st{root};while(!st.empty()){Key k=st.back();st.pop_back();Val z=br.m[k];if(z.kind==1){st.push_back({k.a+1,2*k.b,k.c,k.d});st.push_back({k.a+1,2*k.b+1,k.c,k.d});}else if(z.kind==2){st.push_back({k.a,k.b,k.c+1,2*k.d});st.push_back({k.a,k.b,k.c+1,2*k.d+1});}else if(z.kind==0){
   int w=2*NB>>k.a,h=NV>>k.c;R a=lamE(k.b*w),b=lamE((k.b+1)*w),v0=vE(k.d*h),v1=vE((k.d+1)*h),f[N][N],g[N][N],C[N][N];
   for(int i=0;i<N;++i){R l=.5L*(a+b)+.5L*(b-a)*node[i],s2=(1-l)*(1+l);MinL q=minm(l,s2,M);for(int j=0;j<N;++j){R hh=br.sg*(.5L*(v0+v1)+.5L*(v1-v0)*node[j]);f[i][j]=invh(l,s2,M,q,hh);}}
   for(int i=0;i<N;++i)for(int j=0;j<N;++j){R s=0;for(int p=0;p<N;++p)s+=f[i][p]*Tc[j][p];g[i][j]=s*(j?2:1)/N;}
   for(int j=0;j<N;++j)for(int i=0;i<N;++i){R s=0;for(int p=0;p<N;++p)s+=g[p][j]*Tc[i][p];C[i][j]=j/4<(int)cnt.size()&&i<cnt[j/4]?s*(i?2.L:1.L)/N:0;}
   std::vector<double> o(W,0.);o[0]=.5L*(a+b);o[1]=2/(b-a);o[2]=.5L*(v0+v1);o[3]=2/(v1-v0);int at=8;
   for(int bl=0;bl<(int)cnt.size();++bl)for(int i=0;i<cnt[bl];++i)for(int j=4*bl;j<4*bl+4;++j){R s=0;for(int p=i;p<N;++p)for(int r=j;r<N;++r)s+=C[p][r]*mono[p][i]*mono[r][j];o[at++]=s;}
   cells.insert(cells.end(),o.begin(),o.end());for(int i=0;i<w;++i)for(int j=0;j<h;++j)idx[((br.sg>0?2*NB:0)+k.b*w+i)*NV+k.d*h+j]=n;++n;}}}
 // Tm(lambda): one polynomial of 10 coefficients per lambda bin
 std::vector<double> tm;std::vector<uint16_t> ti;int nt=2*NB;double worst=0;for(int q=0;q<2*NB;++q){R a=lamE(q),b=lamE(q+1),f[N],C[N];for(int i=0;i<N;++i){R l=.5L*(a+b)+.5L*(b-a)*node[i];f[i]=minm(l,(1-l)*(1+l),M).T;}
   for(int i=0;i<N;++i){R s=0;for(int p=0;p<N;++p)s+=f[p]*Tc[i][p];C[i]=s*(i?2.L:1.L)/N;}R t=0;for(int i=10;i<N;++i)t+=fabsl(C[i]);double e=t/f[0];bool good=e<1.7e-16;if(good)worst=std::max(worst,e);
   tm.push_back(good?(double)(.5L*(a+b)):NAN);tm.push_back(2/(b-a));for(int i=0;i<10;++i){R s=0;for(int p=i;p<10;++p)s+=C[p]*mono[p][i];tm.push_back(s);}if(!good)printf("[Tm bin %d lam %.4f %.1e] ",q,(double)a,e);}
 int hole=0;for(auto q:idx)hole+=q==0xFFFF;printf("M %d coefs %s: %d cells %.0f KB, Tm %d cells, holes %.1f%% of bins\n",M,cs.c_str(),n,n*W*8/1024.,nt,100.*hole/idx.size());
 FILE*f=fopen(v[1],"wb");int z=0;for(int b=0;b<3;++b)z=z<<8|(b<(int)cnt.size()?cnt[b]:0);int h[8]={n,W,R0,NB,NV,nt,M,z};fwrite(h,4,8,f);fwrite(idx.data(),2,idx.size(),f);fwrite(ti.data(),2,ti.size(),f);fwrite(tm.data(),8,tm.size(),f);fwrite(cells.data(),8,cells.size(),f);fclose(f);}
