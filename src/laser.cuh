#pragma once
#include "fluid_loop.cuh"

// Uniform cubical finite volumes with insulated faces. E is J per cell,
// referenced to the solid at Tm. Laser power is absorbed power before clipping
// by the domain. Gaussian sigma is the standard deviation, not beam diameter.
namespace scan {
struct Grid {
    int nx,ny,nz;
    double dx,dt,k,rho,cp,L,Tm;
    FN int count()const{return nx*ny*nz;}
    FN loop::Phase phase()const{return {rho*dx*dx*dx,cp,cp,L,Tm};}
    FN bool valid()const{
        return nx>=1&&ny>=1&&nz>=1&&double(nx)*ny*nz<2.e9&&dx>0&&dt>0&&k>0&&
            rho>0&&cp>0&&L>0&&Tm>0&&6.*dt*k<=(rho*cp*dx*dx);
    }
};
struct Spot {
    double watts,x,y,sigma;
    FN bool valid()const{return watts>=0&&watts<1.e20&&sigma>0&&sigma<1.e10&&
        fabs(x)<1.e10&&fabs(y)<1.e10;}
};
FN inline double portion(double a,double b,double mean,double s){
    double inv=0.7071067811865475244/s;
    return .5*(erf((b-mean)*inv)-erf((a-mean)*inv));
}
FN inline double incident(Grid g,Spot s){
    return g.dt*s.watts*portion(0,g.nx*g.dx,s.x,s.sigma)*portion(0,g.ny*g.dx,s.y,s.sigma);
}
// z=0 is the illuminated surface. Read only the old time level.
FN inline double step(Grid g,Spot s,const double* E,int i){
    int x=i%g.nx,y=(i/g.nx)%g.ny,z=i/(g.nx*g.ny);
    auto phase=g.phase(); double t=phase.T(E[i]),net=0.;
    const int delta[]={1,g.nx,g.nx*g.ny};
    const int pos[]={x,y,z},n[]={g.nx,g.ny,g.nz};
    for(int d=0;d<3;d++){
        if(pos[d]>0)net+=phase.T(E[i-delta[d]])-t;
        if(pos[d]+1<n[d])net+=phase.T(E[i+delta[d]])-t;
    }
    double q=g.k*g.dx*net;
    if(!z && s.watts>0)q+=s.watts*portion(x*g.dx,(x+1)*g.dx,s.x,s.sigma)
                              *portion(y*g.dx,(y+1)*g.dx,s.y,s.sigma);
    return E[i]+g.dt*q;
}
#ifdef __CUDACC__
static __global__ void evolve(Grid g,Spot s,const double* prev,double* next){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<g.count())next[i]=step(g,s,prev,i);
}
#endif
} // namespace scan
