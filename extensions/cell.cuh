#pragma once
#include "../src/batch.h"
// Single Thevenin branch, signed constant current per step, positive discharge.
// Synthetic linear OCV(SOC). Throughput is tracked without any life prediction.
namespace cell {
struct Model {double Ah,U0,slope,R0,R1,C1,thermal_C,UA,ambient;};
struct State {double soc,vp,T,throughput_Ah;};
struct Audit {double Vout,end_heat_J,ambient_J,source_J,terminal_J,cap_J;};
LAB_FN inline bool step(Model p,State& x,double I,double dt,Audit& a){
    if(!(p.Ah>0 && p.R0>=0 && p.R1>0 && p.C1>0 && p.thermal_C>0 &&
        p.UA>=0 && p.ambient>0 && x.T>0 && x.soc>=0 && x.soc<=1 &&
        x.throughput_Ah>=0 && dt>0 && dt<1.e9 && fabs(I)<1.e9))return false;
    double z=x.soc-I*dt/(3600.*p.Ah);
    if(!(z>=0. && z<=1.))return false;
    double tau=p.R1*p.C1,ss=I*p.R1,b=x.vp-ss,r=dt/tau;
    double f=-expm1(-r),g=-expm1(-2.*r);
    double vp=x.vp-b*f,avg=p.U0+.5*p.slope*(z+x.soc);
    double src=I*dt*avg,term=I*(dt*(avg-I*p.R0-ss)-b*tau*f);
    double heat=I*I*p.R0*dt+(ss*ss*dt+2.*ss*b*tau*f+.5*b*b*tau*g)/p.R1;
    double store=.5*p.C1*(vp*vp-x.vp*x.vp);
    double next=(p.thermal_C*x.T+heat+dt*p.UA*p.ambient)/(p.thermal_C+dt*p.UA);
    double voltage=p.U0+p.slope*z-vp-I*p.R0;
    if(!(next>0. && next<1.e6 && heat>=-1.e-12 && fabs(voltage)<1.e8 &&
         fabs(src-term-heat-store)<1.e-9*(1.+fabs(src)+fabs(term))))return false;
    a={voltage,heat,dt*p.UA*(next-p.ambient),src,term,store};
    x={z,vp,next,x.throughput_Ah+fabs(I)*dt/3600.};return true;
}
}
