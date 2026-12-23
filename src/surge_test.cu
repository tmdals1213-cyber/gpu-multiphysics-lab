#include "surge.cuh"
#include "batch.h"
using namespace surge;
struct Cases {
    static constexpr int width=6;
    LAB_FN static bool run(int i,double *o){
        Pipe p{50.+25.*(i/4%2),1000.+100.*(i/8%2),1000.};
        double u=1.+.2*(i/16%3);
        double ratios[4]={0.,.5,2.,4.};
        double tau=2.*p.length/p.c;
        double r=ratios[i%4];
        Record a,b;
        if(!ramp<32>(p,u,r*tau,a)||!ramp<64>(p,u,r*tau,b))return false;
        double theory=p.rho*p.c*u/fmax(1.,r);
        if(!(fabs(a.peak-theory)<1e-6 && fabs(b.peak-theory)<1e-6))return false;
        if(r==0.&&!(fabs(b.arrival-.25*tau)<1.e-12 && fabs(b.trough+theory)<1e-6 &&
                    b.energy_error<1.e-12 && b.period_error<1e-6))return false;
        o[0]=b.peak;o[1]=b.trough;o[2]=b.arrival;o[3]=fabs(b.peak-theory);o[4]=b.energy_error;
        return true;
    }
};
int main(){
    Record a;
    CHECK_LAB(!ramp<8>({1.,0.,1000.},1.,.5,a));
    CHECK_LAB(!ramp<8>({50.,1000.,1000.},1.,-.1,a));
    CHECK_LAB(ramp<8>({50.,1000.,1000.},0.,0.,a) && a.peak==0. && a.trough==0.);
    CHECK_LAB(ramp<8>({50.,1000.,1000.},-1.,0.,a)&&fabs(a.trough+1.e6)<1.e-7);
    auto out=lab::batch<Cases>(48);
    double err=0.,energy=0.;
    for(int i=0;i<48;i++){
        err=fmax(err,out[Cases::width*i+4]);
        energy=fmax(energy,out[Cases::width*i+5]);
    }
    std::printf("METRICS instant_Pa=%.9g slow_Pa=%.9g midpoint_s=%.7g max_abs_Pa=%.6g energy=%.5g\n",
        out[1],out[3*Cases::width+1],out[3],err,energy);
    std::printf("VERIFIED surge cases=48\n");
}
