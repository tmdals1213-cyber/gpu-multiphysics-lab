#pragma once
#include <cmath>
#ifdef __CUDACC__
#define MOC_HD __host__ __device__
#else
#define MOC_HD
#endif
namespace surge {
// Linearized water hammer. Uniform, frictionless pipe and a reservoir whose
// pressure is the datum. The exit speed is prescribed, not a valve opening.
// The normalized pressure w=(p-p_res)/(rho*c) has velocity units.
struct Pipe {
    double length,c,rho;
    MOC_HD bool valid()const{
        return length>0 && c>0 && rho>0 && length<1e9 && c<1e6 && rho<1e6;
    }
};
template<int N> struct State {
    static_assert(N>=2,"need at least two intervals");
    double plus[N+1],minus[N+1]; // v+w and v-w
    MOC_HD double v(int i)const{return .5*(plus[i]+minus[i]);}
    MOC_HD double dp(int i,Pipe p)const{return .5*p.rho*p.c*(plus[i]-minus[i]);}
    MOC_HD void uniform(double u){for(int i=0;i<=N;i++)plus[i]=minus[i]=u;}
    MOC_HD void outlet(double u){minus[N]=2.*u-plus[N];}
    // One characteristic step, dt = dx / c. Traverse each array against
    // its propagation direction so no value is read from the next time level.
    MOC_HD void step(double u){
        for(int i=N;i>0;i--)plus[i]=plus[i-1];
        for(int i=0;i<N;i++)minus[i]=minus[i+1];
        plus[0]=minus[0];
        outlet(u);
    }
};
struct Record {double peak,trough,arrival,period_error,energy_error,dt;};
template<int N>
MOC_HD bool ramp(Pipe p,double u0,double duration,Record& out){
    if(!(p.valid() && fabs(u0)<.1*p.c && duration>=0 && duration<=8.*p.length/p.c))return false;
    State<N> a;
    a.uniform(u0);
    double dt=p.length/(N*p.c);
    out={0.,0.,-1.,0.,0.,dt};
    if(duration==0.)a.outlet(0.);
    for(int n=0;n<=12*N;n++){
        if(n>0)a.step(duration==0.?0.:u0*fmax(0.,1.-n*dt/duration));
        double d=a.dp(N,p);
        out.peak=fmax(out.peak,d);out.trough=fmin(out.trough,d);
        if(out.arrival<0.&&fabs(a.dp(N/2,p))>1e-9)out.arrival=n*dt;
        if(duration==0.){
            double energy=0.;
            for(int j=0;j<=N;j++){
                double w=a.dp(j,p)/(p.rho*p.c);
                energy+=(j==0||j==N?.5:1.)*(a.v(j)*a.v(j)+w*w);
            }
            out.energy_error=fmax(out.energy_error,fabs(energy/N-u0*u0));
            if(n==4*N)out.period_error=fabs(d-p.rho*p.c*u0);
        }
    }
    return true;
}
} // namespace surge
