// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// M >= 1 revolutions in extended precision: minimum time and x(lambda, v), v = +-sqrt(1 - Tm/T); M = 0 stands for M -> infinity
#pragma once
#include "tof_ld.hpp"
struct TDM{R T,d1,d2;};
inline TDM tofm(R x,R l,R s2,R Mpi){TD c=tofx(x,l,s2,Mpi);R E=(1-x)*(1+x);return {c.T,c.d1,(3*c.T+5*x*c.d1+2*s2*l*l*l/(c.y*c.y*c.y))/E};}
struct MinL{R x,T;double xd,Td;};
inline TDd tofmd(double x,double l,double s2,double Mpi){double E=(1-x)*(1+x),y=sqrt(s2+l*l*x*x),lx=l*x,eta=lx>0?s2/(y+lx):y-lx,C=l+x*eta,opl=l>0?1+l:s2/(1-l),eK=x>0?opl*s2/(x+y):opl*(y-x)/E,sE=sqrt(E);
  double T=eK+(Mpi+atan2(eta*sE,C)-eta*sE)/(E*sE),d=(3*x*T-2*(s2*lx+eta)/y)/E;return {T,d,(3*T+5*x*d+2*s2*l*l*l/(y*y*y))/E};}
inline MinL minm(R l,R s2,R M){double Mp=M*M_PI,ld=l,sd=s2,x=.2/(M+.5),lo=-.2,hi=.9;for(int k=0;k<60;++k){TDd c=tofmd(x,ld,sd,Mp);if(c.d1>0)hi=x;else lo=x;double n=x-c.d1/c.d2;if(!(n>lo&&n<hi))n=.5*(lo+hi);double d=fabs(n-x);x=n;if(d<1e-13)break;}
  R X=x,Mpi=M*PI_;for(int k=0;k<3;++k){TDM c=tofm(X,l,s2,Mpi);R d=c.d1/c.d2;X-=d;if(fabsl(d)<1e-12L)break;}R T=tofm(X,l,s2,Mpi).T;return {X,T,(double)X,(double)T};}
inline R invm(R l,R s2,R M,const MinL&m,R v,R q=0){ // q = Tm/T if known better than 1 - v^2
  if(q==0)q=(1-v)*(1+v);
  if(M==0){R u=(1-v)*(1+v);R x=sqrtl(1-powl(u,2.L/3));return v<0?-x:x;}
  double vd=v,qd=q,Td=m.Td/qd,Mp=M*M_PI,ld=l,sd=s2,g=sqrt(1-pow(qd,2./3)),lo=v<0?-1:m.xd,hi=v<0?m.xd:1,x=v<0?m.xd-(1+m.xd)*g:m.xd+(1-m.xd)*g;
  for(int k=0;k<40;++k){TDd c=tofmd(x,ld,sd,Mp);double f=c.T-Td;if((f>0)==(v>0))hi=x;else lo=x;double q=c.d1*c.d1-.5*f*c.d2,n=x-(q>0?f*c.d1/q:f/c.d1);if(!(n>lo&&n<hi))n=.5*(lo+hi);double d=fabs(n-x);x=n;if(d<1e-6*std::min(fabs(x-m.xd),1-fabs(x)))break;}
  R X=x,T=m.T/q,Mpi=M*PI_;for(int k=0;k<4;++k){TDM c=tofm(X,l,s2,Mpi);R f=c.T-T,d=f*c.d1/(c.d1*c.d1-.5L*f*c.d2);X-=d;if(fabsl(d)<1e-7L*std::min(fabsl(X-m.x),1-fabsl(X)))break;}
  return X;}
// the same root from the coordinate p = +-sqrt(1 - (Tm/T)^(2/3)); close to the minimum T(x) - Tm is integrated from T', which keeps its relative accuracy
inline R invp(R l,R s2,R M,const MinL&m,R p,R c=0){
  if(c==0)c=sqrtl((1-p)*(1+p));R u=c*c;if(M==0)return p; // T = Tm/(1-x^2)^(3/2)
  R r=p*p*(1+c+u)/(1+c),v=(p<0?-1:1)*sqrtl(r),x=invm(l,s2,M,m,v,u*c),lim=.12L*sqrtl(s2);
  if(fabsl(x-m.x)<lim){static const R gx[5]={0.1488743389816312108848260L,0.4333953941292471907992659L,0.6794095682990244062343274L,0.8650633666889845107320967L,0.9739065285171717200779640L},gw[5]={0.2955242247147528701738930L,0.2692667193099963550912269L,0.2190863625159820439955349L,0.1494513491505805931457763L,0.0666713443086881375935688L};
    R dT=m.T*r/(u*c),Mpi=M*PI_;for(int k=0;k<3;++k){R h=.5L*(x-m.x),q=.5L*(x+m.x),s=0;for(int i=0;i<5;++i)s+=gw[i]*(tofm(q+h*gx[i],l,s2,Mpi).d1+tofm(q-h*gx[i],l,s2,Mpi).d1);R d=(s*h-dT)/tofm(x,l,s2,Mpi).d1;x-=d;if(fabsl(d)<1e-19L)break;}}
  return x;}
// h in (-1, 1): (Tm/T)^(1/3) = (1 - h^2)/(1 + h^2), i.e. h = +-sqrt(d/((1 + c)(1 + c + c^2))), d = 1 - Tm/T, c = (Tm/T)^(1/3)
inline R invh(R l,R s2,R M,const MinL&m,R h){return invp(l,s2,M,m,2*h/(1+h*h),(1-h)*(1+h)/(1+h*h));}
