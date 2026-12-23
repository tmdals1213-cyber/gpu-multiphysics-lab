#include "piston.cuh"
using namespace fsi;
template<int n>
LAB_FN bool mode(Tube p,double beta,double& error,double& energy,double& reaction){
    State<n> s{};
    const double amp=1.e-6*p.L,w=p.c*beta/p.L;
    double time=6.283185307179586/w;
    int steps=int(ceil(time*p.c*n/(.24*p.L)));
    for(int j=0;j<=n;j++)s.x[j]=amp*sin(beta*j/n);
    double dt=time/steps,E0=s.energy(p);
    if(!(E0>0.))return false;
    error=0.;energy=0.;reaction=0.;
    for(int k=1;k<=steps;k++){
        if(!s.advance(p,dt))return false;
        double exact=amp*sin(beta)*cos(w*k*dt);
        double exactSpeed=-amp*sin(beta)*w*sin(w*k*dt);
        error=fmax(error,fmax(fabs(s.x[n]-exact)/amp,fabs(s.v[n]-exactSpeed)/(amp*w)));
        energy=fmax(energy,fabs(s.energy(p)/E0-1.));
        // Remove the inertia of the half fluid cell to recover wall traction.
        double load=p.M*s.force(p,n)/s.mass(p,n)+p.K*s.x[n];
        double ref=(p.K-p.M*w*w)*exact;
        reaction=fmax(reaction,fabs(load-ref)/(amp*p.M*w*w));
    }
    return true;
}
struct Wave {
    static constexpr int width=6;
    LAB_FN static bool run(int i,double* o){
        Tube p{.5+.25*(i%3),.01,i/3%2?1000.:1.2,i/3%2?1400.:340.,0.,0.};
        double b=.8+.2*(i/6%3),w=p.c*b/p.L;
        p.M=(2.+i/18)*p.rho*p.A*p.L;
        p.K=p.M*w*w-p.rho*p.A*p.c*w/tan(b);
        double e1,h1,r1,e2,h2,r2;
        if(!mode<16>(p,b,e1,h1,r1)||!mode<32>(p,b,e2,h2,r2))return false;
        if(!(e2<.4*e1&&e2<.002&&h2<1.e-4&&r2<.003))return false;
        o[0]=e1;o[1]=e2;o[2]=h2;o[3]=r2;o[4]=w;return true;
    }
};
int main(){
    State<8> s{};Tube p{1.,.1,1.,300.,2.,100.};
    CHECK_LAB(!s.advance(p,.1));
    CHECK_LAB(s.advance(p,1e-5)&&s.energy(p)==0.);
    s.x[8]=1e-5;
    CHECK_LAB(s.pressure(p,7)<0. && s.force(p,8)<0.);
    auto y=lab::batch<Wave>(36);double peak[4]={};
    for(int i=0;i<36;i++)for(int j=0;j<4;j++)peak[j]=fmax(peak[j],y[1+i*Wave::width+j]);
    std::printf("METRICS state16=%.6g state32=%.6g energy=%.6g load=%.6g\n",peak[0],peak[1],peak[2],peak[3]);
    std::printf("VERIFIED piston cases=36\n");
}
