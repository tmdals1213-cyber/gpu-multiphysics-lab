#include "moisture.cuh"
#include "../src/batch.h"
#include <algorithm>
using namespace wet;
static void limits(){
    Grid g{4,3,2,.01,.02,.15,.05,2.5e-5,298.15};
    Wall wall{285.15,.012};
    CHECK_LAB(g.valid()&&wall.valid());
    auto bad=g;bad.dt=1.;CHECK_LAB(!bad.valid());
    auto no=wall;no.hm=-1.;CHECK_LAB(!no.valid());
    double eq=saturation(wall.T)*g.volume()/(Rv*g.Tgas);
    CHECK_LAB(exchange(g,wall,{eq,0,0}).deposit==0.);
    auto dry=exchange(g,wall,{.5*eq,0,0});
    CHECK_LAB(dry.vapor==.5*eq && dry.deposit==0.);
    auto film=exchange(g,wall,{0.,.0001*eq,0.});
    CHECK_LAB(film.deposit==0. && film.wall_J<0 && film.vapor==.0001*eq);
    Cell a{2*eq,0,0};
    for(int j=0;j<100;j++)a=exchange(g,wall,a);
    CHECK_LAB(fabs(a.vapor/eq-1.-exp(-100*wall.hm*g.dt/g.h))<1e-12);
    CHECK_LAB(fabs(saturation(T0)-611.2)<1.e-9 && latent(263.)>latent(283.));
    Cell pulse[24]={};Wall sealed[12]={};pulse[0].vapor=1.;
    for(auto &w:sealed)w={298.15,0.};
    g.dt=.01;g.D=0;g.u=-1;g.v=0;
    CHECK_LAB(g.valid()&&step(g,pulse,sealed,3).vapor==1.);
    g.u=0;g.v=1;
    CHECK_LAB(step(g,pulse,sealed,4).vapor==1.);
    g.v=0;g.D=.0001;
    CHECK_LAB(fabs(step(g,pulse,sealed,12).vapor-.01)<1e-15);
}
struct Result {double mg,mass,latent_err,parity;};
static Result run(double temp,int dir,int refine,bool patch){
    Grid g{16,8,6,.01,.02/refine,.12*dir,.04,2.5e-5,298.15};
    CHECK_LAB(g.valid());int n=g.size(),s=g.nx*g.ny;
    double eq=saturation(288.15)*g.volume()/(Rv*g.Tgas);
    std::vector<Cell> a(n,Cell{eq,0,0}),b(n);
    std::vector<Wall> wall(s);
    for(int j=0;j<s;j++){
        int x=dir>0?j%g.nx:g.nx-1-j%g.nx;
        bool active=!patch || (x>=2 && x<9 && j/g.nx>=2 && j/g.nx<6);
        wall[j]={temp,active?.012:0.};CHECK_LAB(wall[j].valid());
    }
    Result r{};
#ifdef __CUDACC__
    Cell *p,*q;Wall *w;
    const size_t bytes=n*sizeof(Cell);
    CHECK_LAB(cudaMalloc(&p,bytes)==cudaSuccess && cudaMalloc(&q,bytes)==cudaSuccess);
    CHECK_LAB(cudaMalloc(&w,s*sizeof(Wall))==cudaSuccess);
    CHECK_LAB(cudaMemcpy(p,a.data(),bytes,cudaMemcpyHostToDevice)==cudaSuccess);
    CHECK_LAB(cudaMemcpy(w,wall.data(),s*sizeof(Wall),cudaMemcpyHostToDevice)==cudaSuccess);
    std::vector<Cell> gpu(n);
#endif
    for(int k=1;k<=200*refine;k++){
        for(int i=0;i<n;i++)b[i]=step(g,a.data(),wall.data(),i);
        a.swap(b);
#ifdef __CUDACC__
        advance<<<(n+127)/128,128>>>(g,p,q,w);CHECK_LAB(cudaGetLastError()==cudaSuccess);
        std::swap(p,q);
#endif
        if(k%(20*refine))continue;
#ifdef __CUDACC__
        CHECK_LAB(cudaMemcpy(gpu.data(),p,bytes,cudaMemcpyDeviceToHost)==cudaSuccess);
        const auto& field=gpu;
#else
        const auto& field=a;
#endif
        double gas=0.,deposited=0.,joules=0.;
        for(int j=0;j<n;j++){
            auto v=field[j];
            CHECK_LAB(v.vapor>=0 && v.deposit>=0 && std::isfinite(v.wall_J));
            gas+=v.vapor; deposited+=v.deposit; joules+=v.wall_J;
            double diff=fabs(v.vapor-a[j].vapor)+fabs(v.deposit-a[j].deposit)+
                fabs(v.wall_J-a[j].wall_J)/Lv;
            CHECK_LAB(diff<1.e-8*eq);
            r.parity=fmax(r.parity,diff/eq);
        }
        r.mg=deposited*1.e6;
        r.mass=fmax(r.mass,fabs(gas+deposited-n*eq)/(n*eq));
        r.latent_err=fmax(r.latent_err,fabs(joules-latent(temp)*(n*eq-gas))/(n*eq*Lv));
    }
#ifdef __CUDACC__
    CHECK_LAB(cudaFree(p)==cudaSuccess&&cudaFree(q)==cudaSuccess&&cudaFree(w)==cudaSuccess);
#endif
    CHECK_LAB(r.mass<1.e-10 && r.latent_err<1.e-10);
    return r;
}
int main(){
    limits();
    auto dry=run(293.15,1,1,false),dew=run(288.15,1,1,false);
    auto cold=run(283.15,1,1,true),rev=run(283.15,-1,1,true);
    auto frost=run(268.15,1,1,true),fine=run(283.15,1,2,true);
    double mass=0.,latent_error=0.,parity=0.;
    for(auto r:{dry,dew,cold,rev,frost,fine}){
        mass=fmax(mass,r.mass);latent_error=fmax(latent_error,r.latent_err);parity=fmax(parity,r.parity);
    }
    double sensitivity=fabs(fine.mg-cold.mg)/fine.mg;
    CHECK_LAB(dry.mg<1.e-10 && dew.mg<1.e-10 && cold.mg>0. && frost.mg>cold.mg);
    CHECK_LAB(fabs(cold.mg-rev.mg)<1.e-10 && sensitivity<.02);
    std::printf("METRICS dry_mg=%.7g dew_mg=%.7g liquid_mg=%.8g ice_mg=%.8g mass=%.5g latent=%.5g dt=%.5g\n",
        dry.mg,dew.mg,cold.mg,frost.mg,mass,latent_error,sensitivity);
#ifdef __CUDACC__
    std::printf("CUDA comparison max_normalized=%.8g\n",parity);
#endif
    std::printf("VERIFIED moisture cases=6\n");
}
