#pragma once
#include "../src/batch.h"
// Fully developed half-channel. Uniform volumetric heating and an isothermal
// wall. The normalized total shear and heat flux are 1-y/delta.
namespace channel {
struct Point {double slope,eddy,thermal;};
LAB_FN inline Point law(double eta,double ret,double pr,double prt,bool mixing){
    double y=eta*ret;
    double ell=mixing?.41*y*(-expm1(-y/26.)):0.;
    double stress=1.-eta;
    double slope=2.*stress/(1.+sqrt(1.+4.*ell*ell*stress));
    double eddy=ell*ell*slope;
    return {slope,eddy,stress/(1./pr+eddy/prt)};
}
struct Section {double Uc,Ub,Tc,avgT,err;};
LAB_FN inline bool integrate(double ret,double pr,double prt,int n,bool mixing,Section& out){
    if(!(ret>0&&ret<1e5&&pr>0&&pr<1e4&&prt>0&&prt<1e3&&n>=2&&n<=1000000))return false;
    Section a{};
    double h=ret/n;
    for(int j=0;j<n;j++){
        double eta=(j+.5)/n,s=1.-eta;
        auto z=law(eta,ret,pr,prt,mixing);
        a.Uc+=h*z.slope; a.Ub+=h*s*z.slope;
        a.Tc+=h*z.thermal; a.avgT+=h*s*z.thermal;
        a.err=fmax(a.err,fabs(z.slope*(1+z.eddy)-s));
        a.err=fmax(a.err,fabs(z.thermal*(1./pr+z.eddy/prt)-s));
    }
    out=a;
    return a.Ub>0. && a.Tc>0. && a.err<1.e-10;
}
}
