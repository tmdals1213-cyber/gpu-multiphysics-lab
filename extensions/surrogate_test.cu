#include "surrogate.cuh"
using namespace emulator;
struct Design {
    static constexpr int width=3;
    LAB_FN static bool run(int i,double* o){
        Point z;int k=i-25;
        double x=i<25?.5*(i%5)-1.:.5*(k%4)-.75;
        double y=i<25?.5*(i/5)-1.:.5*(k/4)-.75;
        if(!source(x,y,z))return false;
        o[0]=z.peak;o[1]=z.work;return true;
    }
};
int main(){
    auto runs=lab::batch<Design>(41);
    Point fit[25];
    for(int i=0;i<25;i++)fit[i]={runs[3*i+1],runs[3*i+2]};
    Quadratic model;CHECK_LAB(model.fit(fit));
    Point z;CHECK_LAB(!model.predict(1.01,0.,z));
    double t=0.,e=0.;
    for(int i=0;i<16;i++){
        CHECK_LAB(model.predict(.5*(i%4)-.75,.5*(i/4)-.75,z));
        t=fmax(t,fabs(z.peak-runs[3*(25+i)+1]));
        e=fmax(e,fabs(z.work-runs[3*(25+i)+2]));
    }
    CHECK_LAB(t<.05&&e<.5);
    // Extra independent check. Lowest predicted peak at 455 W subject to
    // the nominal loss setting's hydraulic work, with a 0.5 J margin.
    double x=(455.-442.5)/52.5,budget=fit[12].work,best=1e9,ybest=0.;
    for(int j=0;j<101;j++){
        double y=-1.+.02*j;Point p;
        CHECK_LAB(model.predict(x,y,p));
        if(p.work<=budget-.5&&p.peak<best){best=p.peak;ybest=y;}
    }
    Point actual,pred;CHECK_LAB(best<1e8&&source(x,ybest,actual)&&model.predict(x,ybest,pred));
    CHECK_LAB(fabs(actual.peak-pred.peak)<.05 && fabs(actual.work-pred.work)<.5 && actual.work<=budget);
    std::printf("METRICS holdout_K=%.7g holdout_J=%.7g loss=%.5g budget_J=%.7g actual_Kdiff=%.6g actual_J=%.7g\n",
        t,e,1.3+.3*ybest,budget,fabs(actual.peak-pred.peak),actual.work);
    std::printf("VERIFIED surrogate cases=41\n");
}
