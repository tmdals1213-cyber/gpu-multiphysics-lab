#include "plant.cuh"
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <stdexcept>
using namespace loop;
void need(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void close(double a,double b,double tol,const char* tag){
 if(!(fabs(a-b)<=tol)){fprintf(stderr,"Mismatch %s %.13g %.13g\n",tag,a,b);throw std::runtime_error(tag);}
}
void units(){
 double q=.00002;
 close(drop({pipe(1.,.01),0.},q),128*mu*q/(pi*1.e-8),1.e-10,"pipe");
 for(auto f:{Resistance{1e8,2e12},Resistance{0,1e13},Resistance{3e9,0}})
    close(evaluate(f,drop(f,q)),q,1.e-14,"inverse");
 Bar b{2.e9,1e-4,.08,6e-5,0,.002,300.};
 auto u=wall(b,320.,0.);close(u.stress,0.,1.e-6,"free bar");
 close(u.deflection,9.6e-5,1.e-13,"thermal expansion");
 b.spring=1e22;close(wall(b,320.,0.).stress,-2.4e6,1.e-6,"constrained bar");
 b.spring=1.e6;u=wall(b,320.,23000.);
 close(u.stress*b.A+b.spring*u.deflection+.002*23000.,0.,1.e-9,"force balance");
 Branch bs[2]={{.8,.01,.04,.0007,.02,12.,1.,b},{.8,.01,.04,.0007,.02,12.,1.,b}};
 Pump pump{50000.,1e12,{1e7,1e11}};
 double T[2]={300.,300.};Port pp[2];
 auto a=solve(pump,.7,bs,T,false,pp);
 close(a.misfit,0.,.001,"loop pressure");close(pp[0].q,pp[1].q,1e-15,"split");
 bs[0].opening=.3;solve(pump,.7,bs,T,false,pp);need(pp[0].q<pp[1].q,"valve");
 bs[0].opening=0;solve(pump,.7,bs,T,false,pp);close(pp[0].q,0.,0.,"shut");
 bs[0].opening=1;T[0]=320.;a=solve(pump,.7,bs,T,true,pp);
 need(a.valid&&pp[0].gap<pp[1].gap&&pp[0].q<pp[1].q,"moving gap");
 close(exchanger(100,100,100,330,300).watts,1500,1e-9,"equal NTU");
 auto h=exchanger(105.,100.,230.,350.,310.);
 close(h.watts,230.*(h.cold_out-310.),1e-8,"cold outlet");
 close(h.watts,100.*(350-h.hot_out),1e-8,"hot outlet");
 close(exchanger(100,0,80,350,310).watts,0.,0.,"no circulation");
 Delay<2> d;d.reset(2.);d.push(5.);close(d.push(7.),2.,0.,"delay");close(d.push(6.),5.,0.,"lag");
 Controller c{.08,.04,.01,.5,.1,1.,1.,0.,320.,0.};
 for(int i=0;i<20;i++)close(c.sample(320,300,.25),1.,0.,"limit");
 close(c.integral,0.,0.,"anti-windup");
 printf("PASS pump, pipes, branching, valve, NTU, control, delay, stress, moving gap\n");
}
void phases(){
 for(int mode:{0,1}){
    Phase p=mode?Phase{.01,4180.,2010.,2256000.,373.15}:Phase{.032,2000.,2300.,170000.,310.15};
    double e=p.from_T(p.transition-4),E0=e;
    e+=p.mass*p.cp1*4.+p.mass*p.latent*.5;
    close(p.T(e),p.transition,1e-9,"latent plateau");
    close(p.fraction(e),.5,1e-12,"latent fraction");
    double source=p.transition+120,cap=2000.,ini=source;
    e=E0;
    for(int i=0;i<150;i++){
        double joule=p.transfer(e,source,cap,70.,.1);source-=joule/cap;
        close(joule,7.*(source-p.T(e)),1e-8,"hot transfer");
    }
    close(p.fraction(e),1.,0.,"hot phase");
    close((ini-source)*cap,e-E0,1e-7,"heat conservation");
    source=p.transition-60;ini=source;E0=e;
    for(int i=0;i<250;i++){
        double joule=p.transfer(e,source,cap,70.,.1);source-=joule/cap;
        close(joule,7.*(source-p.T(e)),1e-8,"cold transfer");
    }
    close(p.fraction(e),0.,0.,"cold phase");
    close((ini-source)*cap,e-E0,1e-7,"cool conservation");
 }
 printf("PASS enthalpy heating/cooling through both phase limits, solid-liquid and ideal liquid-vapor\n");
}
void save_series(int j,const std::vector<Sample>& v){
 char file[48];snprintf(file,sizeof(file),"transient_%d.csv",j);
 auto f=fopen(file,"w");need(f!=nullptr,"output");
 fprintf(f,"t_s,P1_W,P2_W,T1_C,T2_C,flow_T1_C,flow_T2_C,supply_C,ambient_C,exhaust_C,return_C,removed_W,pump_fraction,fan_fraction,Q1_Lmin,Q2_Lmin,dp_kPa,slot_mm,stress_MPa,liquid_fraction,hydraulic_W,err\n");
 for(int i=0;i<800;i++){
    auto a=v[i];
    fprintf(f,"%.2f,%.0f,%.0f,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n",
       (i+1)*.25,a.source1,a.source2,a.plate1-273.15,a.plate2-273.15,a.liquid1-273.15,a.liquid2-273.15,a.tank-273.15,a.airIn-273.15,a.airOut-273.15,a.returnT-273.15,
       a.hxW,a.pump,a.fan,a.flow1*60000,a.flow2*60000,a.dp*.001,a.gap*1000,a.stress*1e-6,a.melt,a.pumpPower,a.relative);
 }
 fclose(f);
}
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define TRY(x) do{cudaError_t e=(x);if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}while(0)
__global__ void run_device(Stats *v,Sample* h){
 int i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i<64)v[i]=simulate(setting(i),10,i<4?h+i*800:nullptr);
}
void parity(const std::vector<Stats>& cpu,const std::vector<Sample>& t){
 Stats *d;Sample *hist;
 std::vector<Stats> gpu(64);std::vector<Sample> samples(3200);
 TRY(cudaMalloc(&d,64*sizeof(Stats)));TRY(cudaMalloc(&hist,3200*sizeof(Sample)));
 run_device<<<2,32>>>(d,hist);TRY(cudaGetLastError());
 TRY(cudaMemcpy(gpu.data(),d,64*sizeof(Stats),cudaMemcpyDeviceToHost));
 TRY(cudaMemcpy(samples.data(),hist,3200*sizeof(Sample),cudaMemcpyDeviceToHost));
 TRY(cudaFree(d));TRY(cudaFree(hist));
 double maxe=0,maxq=0,maxbal=0;
 for(int i=0;i<64;i++){
   need(!gpu[i].invalid,"device integration");
   close(gpu[i].peak1,cpu[i].peak1,1e-6,"peak1");close(gpu[i].peak2,cpu[i].peak2,1e-6,"peak2");
   close(gpu[i].maxMelt,cpu[i].maxMelt,1e-6,"fraction");close(gpu[i].maxStress,cpu[i].maxStress,.5,"stress");
   close(gpu[i].minGap,cpu[i].minGap,1.e-9,"gap");close(gpu[i].op,cpu[i].op,1e-5,"hydraulic energy");
   maxbal=fmax(maxbal,gpu[i].maxResidual);
 }
 for(int i=0;i<3200;i++){
  double e=fabs(samples[i].plate1-t[i].plate1),q=fabs(samples[i].flow1-t[i].flow1)*60000;
  need(e<1e-6&&q<1e-6,"device trajectory");
  maxe=fmax(maxe,e);maxq=fmax(maxq,q);
 }
 printf("PASS CUDA 64 runs | 3200 samples | max T1 error %.6g K | flow %.6g L/min | balance %.6g\n",maxe,maxq,maxbal);
}
#endif
int main(int argc,char** argv){
 try{
    units();phases();
    std::vector<Stats> cpu(64);std::vector<Sample> t(3200),v(800);
    FILE*f=fopen("sweep.csv","w");need(f!=nullptr,"sweep");
    fprintf(f,"case,valve,ua_WK,Tm_C,peak1_C,peak2_C,max_melt,end_melt,gap_min_mm,max_stress_MPa,Re,energy_error,dp_error_Pa,hydraulic_J\n");
    for(int i=0;i<64;i++){
        auto a=setting(i);auto h=simulate(a,10,i<4?v.data():nullptr);cpu[i]=h;
        need(!h.invalid,"invalid physical state / pressure or energy residual");
        fprintf(f,"%d,%.4f,%.4f,%.4f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.5f,%.8g,%.8g,%.8f\n",
        i,a.valve,a.airK,a.melting-273.15,h.peak1-273.15,h.peak2-273.15,h.maxMelt,h.endMelt,h.minGap*1000,h.maxStress*1e-6,h.maxRe,h.maxResidual,h.maxPa,h.op);
        if(i<4){
            printf("%d T1 %.4f C | T2 %.4f C | melt %.5f -> %.5f | gap %.4f mm | balance %.5g\n",i,h.peak1-273.15,h.peak2-273.15,h.maxMelt,h.endMelt,h.minGap*1000,h.maxResidual);
            save_series(i,v);std::copy(v.begin(),v.end(),t.begin()+800*i);
        }
    }
    fclose(f);
    Stats fine=simulate(setting(3),20,nullptr);
    need(!fine.invalid&&cpu[3].maxMelt>0.&&cpu[3].endMelt<cpu[3].maxMelt,"PCM cycle");
    printf("Half dt: peak1 %.8g K, peak2 %.8g K\n",fabs(fine.peak1-cpu[3].peak1),fabs(fine.peak2-cpu[3].peak2));
    need(fabs(fine.peak1-cpu[3].peak1)<.15&&fabs(fine.peak2-cpu[3].peak2)<.15,"dt sensitivity");
#ifdef __CUDACC__
    if(argc==2&&std::string(argv[1])=="gpu")parity(cpu,t);
#else
    (void)argv;need(argc==1,"CPU build");
#endif
 }catch(const std::exception &e){fprintf(stderr,"FAIL %s\n",e.what());return 1;}
}
