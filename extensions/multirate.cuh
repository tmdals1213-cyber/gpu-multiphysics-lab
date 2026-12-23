#pragma once
#include "../src/batch.h"
// Two finite heat capacities. Hold the slow state on a linear trajectory,
// integrate the fast state by midpoint substeps and match the interface work.
namespace mr {
struct Pair {double fast,slow;};
struct Link {double Cf,Cs,G;};
LAB_FN inline bool step(Link a,Pair& x,double dt,int sub,double& heat){
    if(!(a.Cf>0&&a.Cs>0&&a.G>=0&&dt>0&&sub>=1&&sub<=1024&&
        x.fast>0&&x.slow>0&&dt*a.G/a.Cf<=sub&&dt*a.G/a.Cs<=1.))return false;
    double target=x.slow,h=dt/sub;
    for(int it=0;it<48;it++){
        double Q=0.,Tf=x.fast;
        for(int k=0;k<sub;k++){
            double Ts=x.slow+(target-x.slow)*(k+.5)/sub;
            double dQ=h*a.G*(Tf-Ts)/(1.+.5*h*a.G/a.Cf);
            Tf-=dQ/a.Cf;Q+=dQ;
        }
        double next=x.slow+Q/a.Cs;
        if(fabs(target-next)<1e-12){
            if(!(next>0&&Tf>0))return false;
            heat=Q;x={Tf,next};return true;
        }
        target=next;
    }
    return false;
}
}
