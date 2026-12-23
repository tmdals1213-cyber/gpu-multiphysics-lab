#include "multirate.cuh"
using namespace mr;
struct Ratios {
    static constexpr int width=5;
    LAB_FN static bool run(int i,double* o){
        Link a{2.,10.+10.*(i%4),2.+(i/4%3)};
        int sub=1<<(i/12);
        double e0=a.Cf*350.+a.Cs*290.,eq=e0/(a.Cf+a.Cs),err[2],worst=0.;
        double exact=eq+(350.-eq)*exp(-a.G*(1./a.Cf+1./a.Cs));
        for(int j=0;j<2;j++){
            Pair x{350.,290.};int n=8<<j;double Q=0.;
            for(int t=0;t<n;t++){
                double q;
                if(!step(a,x,1./n,sub,q)||q<0)return false;
                Q+=q;
                worst=fmax(worst,fabs((a.Cf*x.fast+a.Cs*x.slow-e0)/e0));
            }
            if(fabs(Q-a.Cs*(x.slow-290.))>1.e-9||fabs(Q-a.Cf*(350.-x.fast))>1.e-9)return false;
            err[j]=fabs(x.fast-exact);
        }
        if(!(err[1]<.3*err[0]&&worst<1.e-12))return false;
        o[0]=err[0];o[1]=err[1];o[2]=worst;o[3]=sub;return true;
    }
};
int main(){
    Pair x{290.,310.}; double q=-1.;
    CHECK_LAB(!step({1.,1.,1.},x,10.,1,q)&&x.fast==290.);
    CHECK_LAB(step({1.,1.,1.},x,.1,4,q)&&q<0.);
    CHECK_LAB(step({1.,1.,0.},x,.1,4,q)&&q==0.);
    auto y=lab::batch<Ratios>(48);double e[3]={};
    for(int j=0;j<48;j++)for(int k=0;k<3;k++)e[k]=fmax(e[k],y[1+j*Ratios::width+k]);
    std::printf("METRICS coarse_K=%.6g fine_K=%.6g energy=%.6g\n",e[0],e[1],e[2]);
    std::printf("VERIFIED multirate cases=48\n");
}
