#pragma once
#include <cmath>
#ifdef __CUDACC__
#define WET_HD __host__ __device__
#else
#define WET_HD
#endif

// Dilute vapor in an isothermal carrier. Cell inventories are kilograms.
// Gas and wall temperatures are prescribed. Heat to wall is positive in J.
// The condensed phase is fixed by the wall temperature for the entire run.
namespace wet {
constexpr double Rv=461.52, Lv=2.50e6, Ls=2.834e6, T0=273.15;
WET_HD inline double latent(double T){return T<T0?Ls:Lv;}
WET_HD inline double saturation(double T){
    return 611.2*exp(latent(T)/Rv*(1./T0-1./T));
}
struct Cell { double vapor,deposit,wall_J; };
struct Grid {
    int nx,ny,nz;
    double h,dt,u,v,D,Tgas;
    WET_HD int size()const{return nx*ny*nz;}
    WET_HD double volume()const{return h*h*h;}
    WET_HD bool valid()const{
        return nx>=2 && ny>=2 && nz>=2 && double(nx)*ny*nz<2e9 &&
            h>1e-9 && h<1e4 && dt>0 && dt<1e6 && D>=0 && Tgas>=240 && Tgas<=340 &&
            (fabs(u)+fabs(v))*dt/h+6*D*dt/(h*h)<=1.;
    }
};
struct Wall {
    double T,hm; // fixed K, mass-transfer velocity in m/s
    WET_HD bool valid()const{return T>=240 && T<=340 && hm>=0 && hm<1.e3;}
};
// Saturation partial pressure at the surface compared to the gas partial
// pressure. The inventory at equilibrium uses the carrier temperature.
WET_HD inline Cell exchange(Grid g,Wall w,Cell x){
    double eq=saturation(w.T)*g.volume()/(Rv*g.Tgas);
    double fraction=-expm1(-w.hm*g.dt/g.h);
    double moved=fmax(-x.deposit,(x.vapor-eq)*fraction);
    x.vapor-=moved;
    x.deposit+=moved;
    x.wall_J+=latent(w.T)*moved;
    return x;
}
// Periodic x and y, impermeable z. Positive upwind scheme with centered
// diffusion. The low-z boundary also exchanges moisture with a wall patch.
// Call with distinct buffers after checking Grid and all Wall inputs.
WET_HD inline Cell step(Grid g,const Cell *old,const Wall *bottom,int i){
    int x=i%g.nx,y=(i/g.nx)%g.ny,s=g.nx*g.ny;
    int xm=x==0?i+g.nx-1:i-1,xp=x==g.nx-1?i+1-g.nx:i+1;
    int ym=y==0?i+s-g.nx:i-g.nx,yp=y==g.ny-1?i+g.nx-s:i+g.nx;
    int zm=i<s?i:i-s,zp=i+s>=g.size()?i:i+s;
    double cx=g.u*g.dt/g.h,cy=g.v*g.dt/g.h,d=g.D*g.dt/(g.h*g.h);
    Cell z=old[i];
    z.vapor=fmax(0.,1.-fabs(cx)-fabs(cy)-6*d)*z.vapor+
        (d+fmax(0.,cx))*old[xm].vapor+(d+fmax(0.,-cx))*old[xp].vapor+
        (d+fmax(0.,cy))*old[ym].vapor+(d+fmax(0.,-cy))*old[yp].vapor+
        d*(old[zm].vapor+old[zp].vapor);
    return i<s ? exchange(g,bottom[i],z) : z;
}
#ifdef __CUDACC__
static __global__ void advance(Grid g,const Cell* old,Cell* next,const Wall* bottom){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<g.size())next[i]=step(g,old,bottom,i);
}
#endif
} // namespace wet
