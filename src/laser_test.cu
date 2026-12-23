#include "batch.h"
#include "laser.cuh"
#include <algorithm>
using namespace scan;
using Vec=std::vector<double>;
constexpr double pi=3.141592653589793;
static double mode(int n){
    // Continuous, insulated cosine decay over a domain of length 1.
    Grid g{n,1,1,1./n,.1/(n*n),1.,1.,1.,50.,500.};
    auto phase=g.phase(); CHECK_LAB(g.valid());
    Spot dark{0.,0.,0.,1.};
    Vec a(n),b(n);
    for(int i=0;i<n;i++)a[i]=phase.from_T(300.+10.*cos(pi*(i+.5)/n));
    for(int t=0;t<n*n;t++){
        for(int i=0;i<n;i++)b[i]=step(g,dark,a.data(),i);
        a.swap(b);
    }
    double err=0;
    for(int i=0;i<n;i++)err=fmax(err,fabs(phase.T(a[i])-300.-10.*cos(pi*(i+.5)/n)*exp(-pi*pi*.1)));
    return err;
}
static void exact(){
    double a=mode(16),b=mode(32);
    CHECK_LAB(b<.28*a && b<.01);
    std::printf("Cosine decay error K n16=%.7g n32=%.7g\n",a,b);
    Grid g{1,1,1,1.,.1,1.,1.,1.,10.,400.};
    double e=-1.; Spot s{60.,.5,.5,.01};
    CHECK_LAB(g.valid()&&s.valid());
    e=step(g,s,&e,0);
    CHECK_LAB(fabs(g.phase().fraction(e)-.5)<1.e-12 && g.phase().T(e)==400.);
    e=step(g,s,&e,0);CHECK_LAB(fabs(g.phase().T(e)-401.)<1.e-12);
    g.dt=.17; s.sigma=0.;CHECK_LAB(!g.valid()&&!s.valid());
}
struct Evidence{Vec peak,final;double error,liquid,end,energy,peakT,parity;};
static Evidence solve(Grid g,double P,int sign){
    CHECK_LAB(g.valid());
    auto phase=g.phase();
    int N=g.count(),active=int(std::lround(.0006/g.dt));
    CHECK_LAB(active>0 && fabs(g.dt*active-.0006)<1.e-12);
    double initial=phase.from_T(1100.);
    Vec a(N,initial),b(N);
    Evidence record{};
#ifdef __CUDACC__
    double *prev,*next;
    size_t bytes=N*sizeof(double);Vec gpu(N);
    CHECK_LAB(cudaMalloc(&prev,bytes)==cudaSuccess&&cudaMalloc(&next,bytes)==cudaSuccess);
    CHECK_LAB(cudaMemcpy(prev,a.data(),bytes,cudaMemcpyHostToDevice)==cudaSuccess);
#endif
    for(int n=0;n<active*3;n++){
        Spot s{n<active?P:0.,.5*g.nx*g.dx+sign*.8*((n+.5)*g.dt-.0003),.5*g.ny*g.dx,8.e-5};
        CHECK_LAB(s.valid());
        record.energy+=incident(g,s);
        for(int i=0;i<N;i++)b[i]=step(g,s,a.data(),i);
        a.swap(b);
#ifdef __CUDACC__
        evolve<<<(N+127)/128,128>>>(g,s,prev,next);
        CHECK_LAB(cudaGetLastError()==cudaSuccess);std::swap(prev,next);
#endif
        if((n+1)%10 && n+1!=active && n+1!=3*active)continue;
#ifdef __CUDACC__
        CHECK_LAB(cudaMemcpy(gpu.data(),prev,bytes,cudaMemcpyDeviceToHost)==cudaSuccess);
        const Vec& out=gpu;
#else
        const Vec& out=a;
#endif
        double total=0.,fraction=0.;
        for(int i=0;i<N;i++){
            CHECK_LAB(std::isfinite(out[i])&&std::isfinite(a[i]));
            total+=out[i]-initial;
            fraction+=phase.fraction(out[i]);
            record.parity=fmax(record.parity,fabs(out[i]-a[i])/(phase.mass*phase.latent));
            record.peakT=fmax(record.peakT,phase.T(out[i]));
        }
        record.error=fmax(record.error,fabs(total-record.energy)/record.energy);
        if(n+1==active){record.peak=out;record.liquid=fraction*g.dx*g.dx*g.dx;}
        if(n+1==3*active){record.final=out;record.end=fraction*g.dx*g.dx*g.dx;}
    }
#ifdef __CUDACC__
    CHECK_LAB(cudaFree(prev)==cudaSuccess&&cudaFree(next)==cudaSuccess);
#endif
    CHECK_LAB(record.error<1.e-9&&record.parity<1.e-8);
    return record;
}
int main(){
    exact();
    Grid g{24,12,8,40.e-6,4.e-6,20.,8000.,500.,240000.,1500.};
    auto f=solve(g,32.,1),r=solve(g,32.,-1),low=solve(g,1.,1);
    double mirror=0;
    for(int i=0;i<g.count();i++){
        int j=i+g.nx-1-2*(i%g.nx);
        mirror=fmax(mirror,fabs(f.peak[i]-r.peak[j])/(g.phase().mass*g.L));
        mirror=fmax(mirror,fabs(f.final[i]-r.final[j])/(g.phase().mass*g.L));
    }
    g.dt*=.5;auto half=solve(g,32.,1);
    double change=fabs(half.liquid-f.liquid)/half.liquid;
    double error=std::max({low.error,f.error,r.error,half.error});
    double parity=std::max({low.parity,f.parity,r.parity,half.parity});
    std::printf("METRICS input_J=%.10g peak_K=%.8g at_off_mm3=%.8g end_mm3=%.8g rel_energy=%.5g mirror=%.5g half=%.6g parity=%.6g\n",
        f.energy,f.peakT,1.e9*f.liquid,1.e9*f.end,error,mirror,change,parity);
    CHECK_LAB(low.liquid==0. && f.liquid>0. && f.end<f.liquid && mirror<1.e-8 && change<.05);
    std::printf("VERIFIED laser cases=4\n");
}
