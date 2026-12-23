#pragma once
#include <cmath>
#ifdef __CUDACC__
#define RH_HD __host__ __device__
#else
#define RH_HD
#endif
namespace rheo {
constexpr double pi=3.141592653589793;
// Steady, isothermal, fully developed laminar flow. SI units.
// Constitutive law tau = yield + consistency * rate^index in a yielded layer.
struct Fluid {double consistency,index,yield;};
struct Section {double q,umax,wall_rate,plug_radius;};
RH_HD inline bool pipe(Fluid m,double radius,double length,double dp,int cells,Section &out){
    if(!(m.consistency>0 && m.consistency<1e20 && m.index>0 && m.index<10 &&
         m.yield>=0 && m.yield<1e15 && radius>0 && radius<1e5 && length>0 &&
         length<1e8 && fabs(dp)<1e14 && cells>=2 && cells<=1000000))return false;
    double wall=fabs(dp)*.5*radius/length;
    if(wall<=m.yield){out={0.,0.,0.,radius};return true;}
    double rp=radius*(m.yield/wall);
    double dr=(radius-rp)/cells,umax=0.,q=0.;
    // u(r) = integral from r to R of the shear rate. Reorder integrals
    // to include the central plug exactly without numerical differentiation.
    for(int j=0;j<cells;j++){
        // Two-point Gauss integration resolves the shear-rate variation
        // at the edge of the plug for both thickening and thinning fluids.
        for(int sign=-1;sign<=1;sign+=2){
            double r=rp+(j+.5+sign*.28867513459481287)*dr;
            double rate=pow(fmax(0.,wall*r/radius-m.yield)/m.consistency,1./m.index);
            umax+=rate*dr*.5;
            q+=rate*dr*.5*pi*r*r;
        }
    }
    double rate=pow((wall-m.yield)/m.consistency,1./m.index);
    if(!(q<1e100 && rate<1e100 && umax<1e100))return false;
    out={copysign(q,dp),copysign(umax,dp),copysign(rate,dp),rp};return true;
}
// Homogeneous Oldroyd-B shear history. Polymer shear and first normal stress
// difference in Pa. Starts from a relaxed or previously sheared state (yy=0).
struct Memory {double shear,N1;};
RH_HD inline bool step(Memory& a,double rate,double viscosity,double relaxation,double dt){
    if(!(viscosity>=0 && viscosity<1e15 && relaxation>0 && relaxation<1e9 &&
         dt>0 && dt<1e9 && fabs(rate)<1e12))return false;
    double f=relaxation/(relaxation+dt);
    double s=f*a.shear+(1.-f)*viscosity*rate;
    double n=f*(a.N1+2.*dt*rate*s);
    if(!(fabs(s)<1e100 && fabs(n)<1e100))return false;
    a={s,n};return true;
}
} // namespace rheo
