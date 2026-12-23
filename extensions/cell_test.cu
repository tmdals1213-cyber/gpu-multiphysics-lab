#include "cell.cuh"
using namespace cell;
struct Pulse {
    static constexpr int width=7;
    LAB_FN static bool run(int i,double *o){
        Model p{3.,3.2,.8,.012,.005*(1+i%3),1000.+500.*(i/3%4),50.,.2*(i/12%2),298.15};
        State x{.6,0.,p.ambient,0.};
        Audit a;double current=(i>=24?-1.:1.)*(.5+.5*(i%4));
        double Q=0.,out=0.,maxE=0.,V=0.,tau=p.R1*p.C1;
        for(int j=0;j<180;j++){
            double I=j<60?current:j<120?0.:-current;
            if(!step(p,x,I,1.,a))return false;
            Q+=a.end_heat_J;out+=a.ambient_J;
            maxE=fmax(maxE,fabs(a.source_J-a.terminal_J-a.end_heat_J-a.cap_J));
            if(j==59||j==119){
                double vp=current*p.R1*(1.-exp(-60./tau))*(j==119?exp(-60./tau):1.);
                double exact=p.U0+p.slope*(.6-current*60./(3600.*p.Ah))-vp-I*p.R0;
                V=fmax(V,fabs(exact-a.Vout));
            }
        }
        double e=fabs(p.thermal_C*(x.T-p.ambient)+out-Q);
        if(!(fabs(x.soc-.6)<1.e-12&&fabs(x.throughput_Ah-fabs(current)/30.)<1e-12&&
             V<1.e-10&&e<1.e-8&&Q>0.&&x.T>p.ambient&&maxE<1.e-10))return false;
        o[0]=Q;o[1]=x.T;o[2]=V;o[3]=maxE;o[4]=e;o[5]=x.throughput_Ah;return true;
    }
};
int main(){
    Model p{3.,3.,1.,.01,.02,100.,50.,.1,298.15};
    State x{.001,0.,298.15,0.};Audit a;
    CHECK_LAB(!step(p,x,5.,60.,a)&&x.soc==.001);
    CHECK_LAB(step(p,x,0.,1.,a)&&a.end_heat_J==0.&&fabs(x.T-298.15)<1.e-12);
    auto u=lab::batch<Pulse>(48);double e[3]={};
    for(int i=0;i<48;i++){
        auto r=u.data()+1+i*Pulse::width;
        for(int j=0;j<3;j++)e[j]=fmax(e[j],r[2+j]);
        if(i>=24)CHECK_LAB(fabs(r[0]-r[-24*Pulse::width])<1.e-10);
    }
    std::printf("METRICS voltage_V=%.7g electric_J=%.7g thermal_J=%.7g\n",e[0],e[1],e[2]);
    std::printf("VERIFIED cell cases=48\n");
}
