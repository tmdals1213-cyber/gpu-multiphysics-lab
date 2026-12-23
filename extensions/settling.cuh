#pragma once
#include "../src/batch.h"
// One-way Stokes drag in a uniform horizontal carrier with a collecting floor.
// Relative to z=0 for a point particle. No drag correction or turbulence.
namespace settling {
struct Gas {double rho,mu,u;};
struct Grain {double rho,d;};
struct Track {double x,z,vx,vz,t;bool deposited;};
LAB_FN inline double tau(Gas a,Grain g){return g.rho*g.d*g.d/(18.*a.mu);}
LAB_FN inline double terminal(Gas a,Grain g){return -9.81*(1.-a.rho/g.rho)*tau(a,g);}
LAB_FN inline double dx(double v,double target,double t,double relax){
    return target*t+(target-v)*relax*expm1(-t/relax);
}
LAB_FN inline bool advance(Gas a,Grain g,Track& s,double dt){
    if(!(g.d>0. && g.d<.01 && a.rho>0. && g.rho>a.rho && g.rho<1.e6 &&
         a.mu>0 && a.mu<1. && fabs(a.u)<1.e4 && s.z>=0 && s.z<1.e6 &&
         fabs(s.x)<1.e12 && fabs(s.vx)<1.e5 && fabs(s.vz)<1.e5 &&
         dt>0 && dt<1.e6))return false;
    if(s.deposited)return true;
    double r=tau(a,g),w=terminal(a,g);
    if(!(r>0 && r<1.e6 && fabs(w)<1.e5))return false;
    // Limit the model to creeping relative motion over the entire interval.
    double speed=fmax(hypot(a.u-s.vx,s.vz),fabs(w));
    if(a.rho*g.d*speed/a.mu>.2)return false;
    bool hit=s.z+dx(s.vz,w,dt,r)<=0.;
    if(hit){
        double l=0.,h=dt;
        for(int i=0;i<55;i++){
            double m=.5*(l+h);
            if(s.z+dx(s.vz,w,m,r)>0.)l=m;else h=m;
        }
        dt=h;
    }
    s.x+=dx(s.vx,a.u,dt,r);s.z=hit?0.:s.z+dx(s.vz,w,dt,r);
    double e=exp(-dt/r);
    s.vx=a.u+(s.vx-a.u)*e;s.vz=w+(s.vz-w)*e;
    s.t+=dt;s.deposited=hit;
    return true;
}
}
