#include "thermal.cuh"
#include <cstdio>
#include <string>
using namespace thermal;
void require(bool ok,const char* err){if(!ok)throw std::runtime_error(err);}
Network example(bool rad){
    Network g;
    Grid heater=g.add(3,2,{30./6,60./6,0.,0.,-1});
    Grid plate=g.add(5,4,{80./20,0.,0.,0.,-1});
    Grid shield=g.add(7,5,{85./35,0.,0.,0.,-1});
    Grid flow=g.add(8,3,{7./24,0.,4.,294.,-1});
    for(int j=0;j<3;j++)for(int i=1;i<8;i++){
        int n=flow.first+8*j+i;g.cells[n].upstream=n-1;
    }
    g.couple(heater,plate,.2,.1,{series(1.,.0005,150.,.0005,.001,25.),0.});
    g.couple(plate,shield,.2,.1,parallel_gap(8.,rad?.85:0.,.9));
    g.couple(shield,flow,.2,.1,{90.,0.});
    g.build();
    return g;
}
void unit_tests(){
    // Reference black-surface exchange and equal temperature limit.
    auto f=Face{0,1,.5,parallel_gap(0.,1.,1.)};
    double q=exchange(f,400.,300.).watts;
    require(std::abs(q-.5*5.670374419e-8*(std::pow(400.,4)-std::pow(300.,4)))<1e-10,"Stefan-Boltzmann");
    require(exchange(f,300.,400.).watts==-q&&exchange(f,333.,333.).watts==0.,"orientation");
    require(exchange({0,1,1.,parallel_gap(0.,0.,1.)},400.,300.).watts==0.,"reflector");
    Network g;auto a=g.add(7,11,{1.,0.,0.,0.,-1}),b=g.add(9,5,{1.,0.,0.,0.,-1});
    g.couple(a,b,.82,.19,{1.,0.});g.build();
    std::vector<double> areas(g.cells.size());
    for(auto f:g.faces){areas[f.a]+=f.area;areas[f.b]+=f.area;}
    for(size_t i=0;i<areas.size();i++)require(std::abs(areas[i]-.82*.19/(i<77?77:45))<1.e-14,"area partition");
    // Closed two-capacity problem. Backward Euler has an exact one-step reference.
    Network z;z.add(2,1,{20.,0.,0.,0.,-1});z.faces.push_back({0,1,.1,{50.,0.}});z.build();
    std::vector<double> t={400.,300.};step(z,t,1.);
    require(std::abs(t[0]-t[1]-100./1.5)<1e-8&&std::abs(t[0]+t[1]-700.)<1e-10,"implicit contact");
    auto saved=t;bool refused=false;
    try{step(z,t,5.,1e-12,0);}catch(const std::runtime_error&){refused=true;}
    require(refused&&t==saved,"unconverged step changed solution");
    Network adv;adv.add(1,1,{2.,0.,5.,299.,-1});adv.build();
    std::vector<double> water={325.};step(adv,water,.1);
    require(std::abs(water[0]-upwind(2.,325.,.1,5.,299.,0.,0.))<1e-9,"advection");
    printf("PASS radiation, reversal, reflector, overlap, contact, rollback, advection\n");
}
std::vector<double> run(double dt,bool rad,bool record){
    Network g=example(rad);std::vector<double> x(g.cells.size(),294.);
    double total=0,peak=0;int n=int(60./dt+.5),max_it=0;
    FILE *out=record?fopen(rad?"with_radiation.csv":"without_radiation.csv","w"):nullptr;
    require(!record||out,"csv");
    if(out)fprintf(out,"seconds,heater_C,plate_C,shield_C,outlet_C,removed_W,energy_error_J\n");
    for(int i=1;i<=n;i++){
        auto a=step(g,x,dt);max_it=std::max(max_it,a.iterations);
        peak=std::max(peak,a.residual_W);
        double outlet=(x[68]+x[76]+x[84])/3,loss=12.*(outlet-294.);
        total+=dt*(60.-loss);
        if(out){
            double stored=0;
            for(size_t j=0;j<x.size();j++)stored+=g.cells[j].cap*(x[j]-294.);
            fprintf(out,"%.6f,%.8f,%.8f,%.8f,%.8f,%.8f,%.10g\n",i*dt,x[0]-273.15,x[6]-273.15,x[26]-273.15,outlet-273.15,loss,stored-total);
        }
    }
    if(out)fclose(out);
    double stored=0;for(size_t j=0;j<x.size();j++)stored+=g.cells[j].cap*(x[j]-294.);
    double rel=std::abs(stored-total)/3600.;
    printf("radiation=%d dt=%.3g nodes=%zu faces=%zu T0=%.6f C relative_energy_error=%.3g residual=%.3g W max_it=%d\n",
           int(rad),dt,x.size(),g.faces.size(),x[0]-273.15,rel,peak,max_it);
    require(rel<1e-7,"open heat balance");return x;
}
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define TRY(x) do{cudaError_t e=(x);if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}while(0)
template<class T>T *upload(const std::vector<T>& v){
    T *p;TRY(cudaMalloc(&p,v.size()*sizeof(T)));TRY(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;
}
void device_test(){
    auto g=example(true);int n=g.cells.size(),nf=g.faces.size();
    std::vector<double> t(n,294.),cpu=t,got=t;
    // Uneven initial state exercises all interfaces on the first step.
    for(int i=0;i<n;i++)cpu[i]=t[i]=294.+(i*31)%29;
    auto cells=upload(g.cells);auto faces=upload(g.faces);auto off=upload(g.offset);auto ref=upload(g.ref);
    View v{cells,faces,off,ref};
    auto old=upload(t),a=upload(t),b=upload(t);auto flux=upload(std::vector<Law>(nf));
    double err=0;int its=0;
    for(int k=0;k<50;k++){
        auto audit=step(g,cpu,.1);its+=audit.iterations;
        // Test the same number of nonlinear iterations for CPU-device parity.
        for(int j=0;j<audit.iterations;j++){
            flux_kernel<<<(nf+63)/64,64>>>(nf,v,a,flux);
            step_kernel<<<(n+63)/64,64>>>(n,v,old,a,flux,.1,b);
            std::swap(a,b);
        }
        TRY(cudaGetLastError());TRY(cudaMemcpy(got.data(),a,n*sizeof(double),cudaMemcpyDeviceToHost));
        for(int i=0;i<n;i++){require(std::isfinite(got[i]),"invalid GPU result");err=std::max(err,std::abs(got[i]-cpu[i]));}
        TRY(cudaMemcpy(old,a,n*sizeof(double),cudaMemcpyDeviceToDevice));
    }
    TRY(cudaFree(cells));TRY(cudaFree(faces));TRY(cudaFree(off));TRY(cudaFree(ref));TRY(cudaFree(old));TRY(cudaFree(a));TRY(cudaFree(b));TRY(cudaFree(flux));
    require(err<1e-8,"CPU / GPU mismatch");printf("PASS GPU parity max_K=%.10g sweeps=%d\n",err,its);
}
#endif
int main(int argc,char**argv){
 try{
  unit_tests();
  auto a=run(.1,true,true),b=run(.1,false,true),c=run(.05,true,false);
  double change=0;
  for(size_t j=0;j<a.size();j++)change=std::max(change,std::abs(a[j]-c[j]));
  printf("halved dt: max node difference %.8g K\n",change);
  require(a[0]<b[0]&&change<.1,"thermal response");
#ifdef __CUDACC__
  if(argc>1&&std::string(argv[1])=="gpu")device_test();
#else
  require(argc==1,"CPU build");
#endif
 }catch(const std::exception &e){fprintf(stderr,"%s\n",e.what());return 1;}
}
