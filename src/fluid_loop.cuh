#pragma once
#include "thermal.cuh"
// SI units, Kelvin. Dynamic storage is external to the stateless pressure solver.
#ifdef __CUDACC__
#define FN __host__ __device__
#else
#define FN
#endif
namespace loop {
constexpr double pi=3.141592653589793,rho=970.,mu=.009,cp=3500.,rCp=rho*cp;
FN inline double clip(double x,double lo,double hi){return x<lo?lo:x>hi?hi:x;}
struct Resistance{double a,b;}; // dp = a q + b q |q|, positive q
FN inline double drop(Resistance r,double q){return (r.a+r.b*fabs(q))*q;}
FN inline double evaluate(Resistance r,double dp){
    return dp>0?2.*dp/(r.a+sqrt(r.a*r.a+4.*r.b*dp)):0.;
}
FN inline double pipe(double L,double D){return 128.*mu*L/(pi*D*D*D*D);}
FN inline double slit(double L,double W,double h){return 12.*mu*L/(W*h*h*h);}
FN inline double minor(double K,double D){
    double area=pi*D*D/4.;return .5*rho*K/(area*area);
}
struct Bar{double E,A,L,alpha,spring,Aload,ref;};
struct Motion{double deflection,stress;};
// Positive displacement reduces the slot. Gauge pressure opens it.
FN inline Motion wall(Bar b,double T,double gauge){
    double free_u=b.alpha*b.L*(T-b.ref), k=b.E*b.A/b.L;
    double u=(k*free_u-b.Aload*gauge)/(k+b.spring);
    return {u,b.E*(u-free_u)/b.L};
}
struct Branch{double length,diameter,width,height,slotLength,K,opening;Bar bar;};
struct Pump{double stall,slope;Resistance common;};
struct Result{double branch_dp,total,head,misfit,max_re;bool valid;};
struct Port{double q,gap,stress,re;};
FN inline Port branch(Branch b,double p,double T,bool elastic){
    Motion u=elastic?wall(b.bar,T,.5*p):Motion{0.,0.};
    double h=b.height-u.deflection;
    if(!(h>0.))return {0,h,u.stress,0};
    if(b.opening<=0.)return {0,h,u.stress,0};
    double q=evaluate({pipe(b.length,b.diameter)+slit(b.slotLength,b.width,h),
                       minor(b.K/(b.opening*b.opening),b.diameter)},p);
    double re=fmax(4.*rho*q/(pi*b.diameter*mu),2.*rho*q/(mu*(b.width+h)));
    return {q,h,u.stress,re};
}
template<int n> FN Result solve(Pump pump,double speed,const Branch (&bs)[n],const double (&T)[n],bool elastic,Port (&ports)[n]){
    double pmax=pump.stall*speed*speed,lo=0,hi=pmax;
    Result r={};
    for(int it=0;it<38;it++){
        double p=.5*(lo+hi),Q=0,re=0;bool ok=true;
        for(int j=0;j<n;j++){
            ports[j]=branch(bs[j],p,T[j],elastic);
            Q+=ports[j].q;re=fmax(re,ports[j].re);
            if(!(ports[j].gap>0&&ports[j].q>=0&&bs[j].opening>=0&&bs[j].opening<=1))ok=false;
        }
        double head=pmax-pump.slope*Q*Q;
        double f=p+drop(pump.common,Q)-head;
        r={p,Q,head,f,re,ok};
        if(f<0)lo=p;else hi=p;
    }
    return r;
}
// Counterflow epsilon-NTU. Handles equal rates, zero capacity and reversed heat transfer.
struct Heat{double watts,hot_out,cold_out;};
FN inline Heat exchanger(double ua,double ch,double cc,double th,double tc){
    if(ch<=0||cc<=0||ua<=0)return {0.,th,tc};
    double low=fmin(ch,cc),cr=low/fmax(ch,cc),ntu=ua/low;
    double b=-expm1(-ntu*(1.-cr));
    double eps=1.-cr<1.e-9?ntu/(1.+ntu):b/(1.-cr+cr*b);
    double q=eps*low*(th-tc);
    return {q,th-q/ch,tc+q/cc};
}
// Higher temperature requests more cooling. Derivative on sensor; conditional integration.
struct Controller{
    double kp,ki,kd,bias,lo,hi,tau,integral,prev,slope;
    FN double sample(double T,double setpoint,double dt){
        double err=T-setpoint;
        slope=(tau*slope+T-prev)/(tau+dt);prev=T;
        double base=bias+kp*err+kd*slope;
        double attempt=base+integral+ki*err*dt;
        if(!((attempt>=hi&&err>0)||(attempt<=lo&&err<0)))integral+=ki*err*dt;
        return clip(base+integral,lo,hi);
    }
};
template<int N> struct Delay{
    double a[N];int cursor;
    FN void reset(double x){for(int j=0;j<N;j++)a[j]=x;cursor=0;}
    FN double push(double x){double y=a[cursor];a[cursor]=x;cursor=(cursor+1)%N;return y;}
};
// Isobaric enthalpy with separate sensible capacities. The hot phase may be
// liquid or vapor. No interface tracking, nucleation, vapor advection or dryout.
struct Phase{
    double mass,cp1,cp2,latent,transition;
    FN double T(double E)const{
        return transition+(E<0?E/(mass*cp1):fmax(E-mass*latent,0.)/(mass*cp2));
    }
    FN double fraction(double E)const{return clip(E/(mass*latent),0.,1.);}
    FN double from_T(double t)const{return t<transition?mass*cp1*(t-transition):
        mass*(latent+cp2*(t-transition));}
    // Backward-Euler coupling of a finite hot mass to this storage via G.
    FN double transfer(double &E,double Ts,double Cs,double G,double dt)const{
        double scale=G*dt/(1.+G*dt/Cs);
        double q=scale*(Ts-transition);
        if(E+q<0)q=(q-scale*E/(mass*cp1))/(1.+scale/(mass*cp1));
        else if(E+q>mass*latent)q=(q-scale*(E-mass*latent)/(mass*cp2))/(1.+scale/(mass*cp2));
        E+=q;return q;
    }
};
}
