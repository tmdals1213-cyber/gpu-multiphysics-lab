#include "channel.cuh"
using namespace channel;
struct Case {
    static constexpr int width=6;
    LAB_FN static bool run(int i,double* o){
        double f[]={180.,395.,590.,1000.},p[]={.7,1.,4.,7.},t[]={.7,.85,1.};
        double r=f[i%4],pr=p[i/4%4],pt=t[i/16];
        Section a,b,s;
        if(!integrate(r,pr,pt,1024,false,s)||!integrate(r,pr,pt,1024,true,a)||
           !integrate(r,pr,pt,2048,true,b))return false;
        auto w=law(0.,r,pr,pt,true),c=law(1.,r,pr,pt,true);
        if(!(w.eddy==0.&&w.slope==1.&&fabs(w.thermal-pr)<1.e-12&&c.slope==0.&&c.thermal==0.))return false;
        double limit=fmax(fabs(3*s.Ub/r-1.),fabs(2*s.Tc/(r*pr)-1.));
        double d=fmax(fabs(a.Ub/b.Ub-1.),fabs(a.Tc/b.Tc-1.));
        if(!(limit<1.e-6&&d<.001&&a.Ub<s.Ub&&a.Tc<s.Tc))return false;
        o[0]=b.Ub;o[1]=b.Tc;o[2]=limit;o[3]=d;o[4]=b.err;return true;
    }
};
int main(){
    Section s;CHECK_LAB(!integrate(180.,.7,0.,64,true,s));
    auto a=lab::batch<Case>(48);
    double lim=0.,d=0.,bal=0.;
    for(int j=0;j<48;j++){
        auto x=a.data()+1+j*Case::width;
        lim=fmax(lim,x[2]);d=fmax(d,x[3]);bal=fmax(bal,x[4]);
        if(j>=16)CHECK_LAB(x[1]>x[1-16*Case::width]);
    }
    std::printf("METRICS laminar_rel=%.7g refinement=%.7g balance=%.7g\n",lim,d,bal);
    std::printf("VERIFIED channel cases=48\n");
}
