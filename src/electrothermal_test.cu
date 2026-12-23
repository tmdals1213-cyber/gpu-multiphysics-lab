#include "batch.h"
#include "electrothermal.cuh"
using namespace electro;
static void exact(){
    double t[3]={300.,300.,300.};
    Joint e[3]={{2,1,2.,0.,0.,.5},{1,0,4.,0.,0.,.5},{2,0,3.,0.,0.,.5}};
    Field<3,3> h;
    CHECK_LAB(dc(e,t,300,9,h));
    CHECK_LAB(fabs(h.volts[2]-18.)<1e-10 && fabs(h.volts[1]-12.)<1e-10);
    CHECK_LAB(fabs(h.amps[0]-3.)<1e-10 && fabs(h.amps[2]-6.)<1e-10 && fabs(h.load-162.)<1e-9);
    CHECK_LAB(dc(e,t,300,-9,h)&&fabs(h.load-162.)<1e-9&&fabs(h.amps[2]+6.)<1e-10);
    CHECK_LAB(dc(e,t,300,0,h)&&h.load==0.);
    e[0].r0=-1.; CHECK_LAB(!dc(e,t,300,9,h));
    Joint open[1]={{0,2,1.,0.,0.,.5}}; Field<3,1> invalid;
    CHECK_LAB(!dc(open,t,300,9,invalid));
    Joint r[1]={{1,0,.1,.004,.5,.5}};
    double x[2]={300.,300.}; Cell c[2]={{3.,.1},{3.,.1}}; Audit audit{};
    CHECK_LAB(!advance(r,c,300.,300.,10.,-1.,x,audit)&&x[0]==300.);
    // Deliberately noncontractive feedback must not commit a partial state.
    CHECK_LAB(!advance(r,c,300.,300.,1000.,1.,x,audit)&&x[0]==300.&&x[1]==300.);
    double errors[2]={};
    for(int p=0;p<2;p++){
        x[0]=x[1]=300.;double dt=.5/(p+1);
        for(int k=0;k<80*(p+1);k++)CHECK_LAB(advance(r,c,300.,300.,10.,dt,x,audit));
        // C_total*d(theta)/dt = 10 W - 0.16 W/K * theta
        double target=300.+62.5*(1.-exp(-.16*40./6.));
        errors[p]=fabs(x[0]-target);
        double discrete=300.+62.5*(1.-pow(1.+dt*.16/6.,-80*(p+1)));
        CHECK_LAB(fabs(x[0]-discrete)<1.e-8 && fabs(x[1]-x[0])<1e-10);
    }
    CHECK_LAB(errors[1]<.52*errors[0]);
    std::printf("Transient analytic error K dt0.5=%.7g dt0.25=%.7g\n",errors[0],errors[1]);
}
struct Pair {
    static constexpr int width=9;
    LAB_FN static bool run(int id,double *o){
        double I=(id/2%4+1)*87.5;
        double r=(id%2?16.:11.)*1.e-6,ua=.04*(1+id/8%4);
        double beta=id>=32?.0039:0.;
        Joint e[3]={{3,2,4e-6,.0039,1.2,.5},{2,1,r,beta,.3,.5},{1,0,4e-6,.0039,1.2,.5}};
        Cell c[4]={{8.,ua},{2.,.2*ua},{2.,.2*ua},{8.,ua}};
        double t[4]={298.15,298.15,298.15,298.15}; Audit a;
        double worst=0.,p=0.,q=0.,kcl=0.;
        for(int n=0;n<180;n++){
            if(!advance(e,c,298.15,298.15,I,2.,t,a))return false;
            worst=fmax(worst,a.heat_error); kcl=fmax(kcl,a.kcl);
            p=fmax(p,a.power_error);q=fmax(q,fabs(t[1]-t[2]));
        }
        Field<4,3> h;
        if(!dc(e,t,298.15,I,h))return false;
        double joint=(h.volts[2]-h.volts[1])*h.amps[1];
        if(!(q<1e-8&&t[1]>t[0]&&t[0]>298.15&&worst<1e-8&&kcl<1e-8&&p<1e-8))return false;
        if(beta==0&&fabs(joint-I*I*r)>1.e-10)return false;
        o[0]=t[0];o[1]=t[1];o[2]=h.volts[3];o[3]=joint;o[4]=worst;o[5]=kcl;o[6]=p;o[7]=h.load;
        return true;
    }
};
int main(){
    exact();
    auto y=lab::batch<Pair>(64);
    double m[3]={};
    for(int i=0;i<64;i++){
        auto row=y.data()+Pair::width*i+1;
        for(int j=0;j<3;j++)m[j]=fmax(m[j],row[4+j]);
        if(i%2)CHECK_LAB(row[1]>row[1-Pair::width]);
    }
    auto a=y.data()+Pair::width*6+1;auto b=a+Pair::width;
    std::printf("METRICS low_W=%.8f high_W=%.8f heat_W=%.5g kcl_A=%.5g power_W=%.5g\n",
        a[3],b[3],m[0],m[1],m[2]);
    std::printf("VERIFIED electrothermal cases=64\n");
}
