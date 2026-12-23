#pragma once
#include "../src/batch.h"
// Gamma-law Euler equations, conservative first-order local Lax-Friedrichs
// flux, transmissive end cells. Units must be internally consistent.
namespace gas1 {
constexpr double gm=1.4;
struct U{double d,m,e;};
LAB_FN inline U state(double d,double u,double p){return {d,d*u,p/(gm-1.)+.5*d*u*u};}
LAB_FN inline double pressure(U a){return (gm-1.)*(a.e-.5*a.m*a.m/a.d);}
LAB_FN inline bool ok(U a){return a.d>0&&a.d<1.e50&&pressure(a)>0&&a.e<1.e50;}
LAB_FN inline double speed(U a){return fabs(a.m/a.d)+sqrt(gm*pressure(a)/a.d);}
LAB_FN inline U flux(U a){
    double u=a.m/a.d,p=pressure(a);return {a.m,u*a.m+p,u*(a.e+p)};
}
LAB_FN inline U face(U a,U b){
    auto x=flux(a),y=flux(b);double s=fmax(speed(a),speed(b));
    return {.5*(x.d+y.d-s*(b.d-a.d)),.5*(x.m+y.m-s*(b.m-a.m)),.5*(x.e+y.e-s*(b.e-a.e))};
}
LAB_FN inline bool update(const U* a,int n,int i,double ratio,U& out){
    if(!(n>=2&&i>=0&&i<n&&ratio>0))return false;
    U x=a[i],l=a[i?i-1:i],r=a[i+1<n?i+1:i];
    if(!(ok(x)&&ok(l)&&ok(r)&&ratio*fmax(speed(x),fmax(speed(l),speed(r)))<=.9))return false;
    U lo=face(l,x),hi=face(x,r);
    U y{x.d+ratio*(lo.d-hi.d),x.m+ratio*(lo.m-hi.m),x.e+ratio*(lo.e-hi.e)};
    if(!ok(y))return false;
    out=y;return true;
}
#ifdef __CUDACC__
static __global__ void march(const U* x,U* y,int n,double r){
    int i=threadIdx.x+blockIdx.x*blockDim.x;
    if(i<n&&!update(x,n,i,r,y[i]))y[i]={0.,0.,0.};
}
#endif
}
