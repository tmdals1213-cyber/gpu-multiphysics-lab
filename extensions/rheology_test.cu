#include "../src/batch.h"
#include "rheology.cuh"
using namespace rheo;
struct Sweep {
    static constexpr int width=7;
    LAB_FN static bool run(int id,double *o){
        double R=.0005,L=.02,dp=(id%2?1.:-1.)*(2000.+1000.*(id/2%3));
        double tw=fabs(dp)*R/(2.*L);
        double exponent[]={.4,.65,1.,1.2};
        double n=exponent[id/6%4];
        double beta[]={0.,.25,.75,1.1};
        double b=beta[id/24];
        Fluid m{4.,n,tw*b};
        Section a,f;
        if(!pipe(m,R,L,dp,128,a)||!pipe(m,R,L,dp,256,f))return false;
        if(b>=1.){
            if(a.q!=0.||a.plug_radius!=R||f.wall_rate!=0.)return false;
        }
        double z=fmax(0.,1.-b),p=1./n;
        double scale=copysign(pow(tw/m.consistency,p)*pow(z,p+1.),dp);
        double exact=pi*R*R*R*scale*(b*b/(1+p)+2*b*z/(2+p)+z*z/(3+p));
        double err=fabs(f.q-exact)/fmax(1.e-25,fabs(exact));
        double coarse=fabs(a.q-exact)/fmax(1.e-25,fabs(exact));
        if(!(err<2e-5 && err<=.45*coarse+1.e-12))return false;
        if(!(fabs(f.umax-R*scale/(1+p))<=2e-5*fabs(f.umax)+1.e-14))return false;
        if(n==1. && b==0. && fabs(f.q/(pi*dp*R*R*R*R/(8.*m.consistency*L))-1.)>1.e-5)return false;
        // A separate shear test, not a pressure-dependent elastic pipe model.
        double rate=dp/200.,eta=2.,tau=.25;
        Memory v{};
        for(int j=0;j<400;j++)if(!step(v,rate,eta,tau,.0025))return false;
        double s=eta*rate*(1.-exp(-4.)),N=2.*eta*tau*rate*rate*(1.-5.*exp(-4.));
        double se=fabs(v.shear/s-1.),ne=fabs(v.N1/N-1.);
        if(!(se<.001 && ne<.002))return false;
        double before=v.shear;
        for(int j=0;j<400;j++)if(!step(v,0.,eta,tau,.0025))return false;
        if(fabs(v.shear/before-exp(-4.))>.001)return false;
        o[0]=f.q;o[1]=f.umax;o[2]=f.plug_radius;o[3]=err;o[4]=se;o[5]=ne;return true;
    }
};
int main(){
    Section s;
    CHECK_LAB(!pipe({1.,0.,1.},.01,.3,10.,8,s));
    CHECK_LAB(pipe({2.,.5,10.},.01,.05,100.,16,s)&&s.q==0.);
    Memory a{1.,2.};
    CHECK_LAB(!step(a,1.,1.,0.,.1)&&a.shear==1. && a.N1==2.);
    auto u=lab::batch<Sweep>(96);
    double e[3]={};
    for(int i=0;i<96;i++){
        auto r=u.data()+1+i*Sweep::width;
        if(i%2)CHECK_LAB(fabs(r[0]+r[-Sweep::width])<1e-20);
        for(int j=0;j<3;j++)e[j]=fmax(e[j],r[3+j]);
    }
    std::printf("METRICS flow_rel=%.7g shear_rel=%.7g normal_rel=%.7g\n",e[0],e[1],e[2]);
    std::printf("VERIFIED rheology cases=96\n");
}
