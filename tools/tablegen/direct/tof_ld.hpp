// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Ozan Güven. Original author of g-lam: https://github.com/ozan-g/g-lam
// extended-precision (x87) zero-rev time of flight and its inverse; formulation of docs/tof_formulation.md
#pragma once
#include <cmath>
#include <algorithm>
typedef long double R;
static const R PI_=3.14159265358979323846264338327950288L;
inline R asinm(R z){ // (asin(s)-s)/s^3 with z=s^2, |z|<.3 (also z<0)
    R t=1.L/6,s=t; for(int k=2;k<60;++k){t*=z*(2*k-1)*(2*k-1)/((R)(2*k)*(2*k+1)); s+=t; if(fabsl(t)<1e-21L*fabsl(s))break;} return s;}
struct TD{R T,d1,y;};
inline TD tofx(R x,R l,R s2,R Mpi=0){
    R E=(1-x)*(1+x),y=sqrtl(s2+l*l*x*x),lx=l*x,eta=lx>0?s2/(y+lx):y-lx,C=l+x*eta;
    R opl=l>0?1+l:s2/(1-l),eK=x>0?opl*s2/(x+y):opl*(y-x)/E,z=E*eta*eta,G;
    if(C>0&&fabsl(z)<.25L&&Mpi==0)G=eta*eta*eta*asinm(z);
    else if(E>0){R sE=sqrtl(E),psi=atan2l(eta*sE,C);G=(Mpi+psi-eta*sE)/(E*sE);}
    else{R sE=sqrtl(-E),w=eta*sE;G=(w-asinhl(w))/(-E*sE);}
    R T=eK+G,d;
    if(Mpi==0&&fabsl(E)<1e-6L&&x>0){R h=1e-5L; (void)h; d=-.4L*(1-l*l*l*l*l);}
    else d=(3*x*T-2*(s2*lx+eta)/y* 1.L)/E; // Izzo: 3xT-2+2 l^3 x/y ; see below
    d=Mpi==0&&fabsl(E)<1e-6L&&x>0?d:(3*x*T-2+2*l*l*l*x/y)/E;
    return {T,d,y};
}
// double-precision twin for the starting value
struct TDd{double T,d1,d2;};
inline TDd tofd(double x,double l,double s2){
    double E=(1-x)*(1+x),y=sqrt(s2+l*l*x*x),lx=l*x,eta=lx>0?s2/(y+lx):y-lx,C=l+x*eta;
    double opl=l>0?1+l:s2/(1-l),eK=x>0?opl*s2/(x+y):opl*(y-x)/E,z=E*eta*eta,G;
    if(C>0&&fabs(z)<.1){static const double c[]={1./6,3./40,15./336,105./3456,945./42240,10395./599040,135135./9676800,2027025./175472640,.009761609529194078,.00839033580961681,.007312525873598845,.006447210311889649};double s=0;for(int k=11;k>=0;--k)s=s*z+c[k];G=eta*eta*eta*s;}
    else if(E>0){double sE=sqrt(E);G=(atan2(eta*sE,C)-eta*sE)/(E*sE);}
    else{double sE=sqrt(-E),w=eta*sE;G=(w-asinh(w))/(-E*sE);}
    double T=eK+G; if(fabs(E)<1e-3&&x>0){double a=-.4*(1-l*l*l*l*l);return {T,a,0};}
    double d=(3*x*T-2+2*l*l*l*x/y)/E; return {T,d,(3*T+5*x*d+2*s2*l*l*l/(y*y*y))/E};}
inline R invx(R l,R s2,R T,double x0=NAN){
    double Td=T,ld=l,sd=s2,lo=-1,hi=2/Td+2,x=x0==x0?x0:Td>3?pow(M_PI/Td,2./3)*.5-1:std::min(.9,1/Td);
    for(int k=0;k<60;++k){TDd c=tofd(x,ld,sd);double f=c.T-Td;if(f>0)lo=x;else hi=x;
        double q=c.d1*c.d1-.5*f*c.d2,n=x-(q>0?f*c.d1/q:f/c.d1);if(!(n>lo&&n<hi))n=.5*(lo+hi);double dx=fabs(n-x);x=n;if(dx<1e-11*(1+x))break;}
    R X=x;for(int k=0;k<4;++k){TD c=tofx(X,l,s2);R dx=(c.T-T)/c.d1;X-=dx;if(fabsl(dx)<1e-13L*(1+X))break;}
    return X;}
