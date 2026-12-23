#pragma once
#include <cmath>
#ifdef __CUDACC__
#define V5 __host__ __device__
#else
#define V5
#endif
// Periodic carrier duct. SI units. Sensible storage belongs to walls alone.
// Water inventory = vapor + film. Thermal storage = wall sensible + vapor latent.
namespace vapor5 {
constexpr int N=48;
constexpr double dx=.01,V=.0016*dx,L=2.5e6,Rv=461.52,C=2.5,D=2.5e-5;
V5 inline double sat(double K){return 611.*exp((L/Rv)*(1./273.15-1./K))/(Rv*K);}
struct Cell {double vapor,film,T;};
struct Data {double t,hot,cold,filmLost,liquid,gaseous,heatOut,evapW,condW,profile[N];};
struct Result {double energy,mass,loss,liquid,vaporDelta,high,low,courant;};
// Upwind + centered diffusion; outgoing flux at one face enters the next cell.
V5 inline bool move(const Cell *x,double *m,double c,double d){
 if(!(fabs(c)+2*d<=1.&&d>=0.))return false;
 for(int i=0;i<N;i++)m[i]=(1.-fabs(c)-2*d)*x[i].vapor+
   (d+fmax(c,0.))*x[(i+N-1)%N].vapor+(d+fmax(-c,0.))*x[(i+1)%N].vapor;
 return true;
}
// Backward Euler for finite-rate film exchange. Positive dm evaporates.
// A bounded monotone root avoids negative mass when a film runs out.
V5 inline double interfaceStep(Cell &x,double m,double dt,double k,double W,double U,double ambient){
 double A=C+U*dt,B=C*x.T+dt*(W+U*ambient);
 double a=-m,b=fmin(x.film,(B-200.*A)/L);
 double dm=0.;
 if(k>0.){
  for(int j=0;j<43;j++){
   double mid=(a+b)*.5;
   double r=mid-dt*k*(V*sat((B-L*mid)/A)-m-mid);
   if(r>0)b=mid;else a=mid;
  }
  dm=(a+b)*.5;
  if(b==x.film && dt*k*(V*sat((B-L*b)/A)-m-b)>=b)dm=b;
 }
 x.T=(B-L*dm)/A;x.film-=dm;x.vapor=m+dm;
 return dm;
}
V5 inline Result run(int id,int sub,Data *out){
 const double dt=.5/sub,u=(.10+.07*(id%4))*(id/4%2?-1.:1.);
 const double coef=3.+(id/8)*2.,c=u*dt/dx,d=D*dt/(dx*dx);
 Cell x[N];double m[N],M0=0.,vap0=0.,hot0=0.;
 for(int i=0;i<N;i++){
   double f=i<6?8.e-5:0.;
   x[i]={V*sat(290.15),f,295.15};
   hot0+=f;M0+=f+x[i].vapor;vap0+=x[i].vapor;
 }
 double src=0.,sink=0.;
 Result r{};r.courant=fabs(c);r.low=1.e6;
 for(int n=0;n<180*sub;n++){
  if(!move(x,m,c,d))return {};
  double mass=0.,gas=0.,wall=0.,hot=0.,cold=0.,left=0.,gain=0.,qout=0.,he=0.,hc=0.;
  for(int i=0;i<N;i++){
   bool h=i<6,b=i>=24&&i<30;
   double w=h&&n<120*sub?1.2:0.,ua=b?.42:h?.018:0.,amb=b?290.15:295.15;
   double dm=interfaceStep(x[i],m[i],dt,h||b?coef:0.,w,ua,amb);
   if(!(x[i].film>=0.&&x[i].vapor>=0.&&x[i].T>=250.&&x[i].T<400.))return {};
   if(h){hot+=x[i].T/6.;left+=x[i].film;he+=dm*L/dt;}
   if(b){cold+=x[i].T/6.;gain+=x[i].film;hc-=dm*L/dt;}
   src+=w*dt;qout+=ua*(x[i].T-amb);
   mass+=x[i].film+x[i].vapor;gas+=x[i].vapor;wall+=C*(x[i].T-295.15);
  }
  sink+=qout*dt;
  r.energy=fmax(r.energy,fabs(wall+(gas-vap0)*L+sink-src)/fmax(1.,src));
  r.mass=fmax(r.mass,fabs(mass-M0)/M0);r.loss=1.e6*(hot0-left);r.liquid=gain*1.e6;
  r.vaporDelta=(gas-vap0)*1.e6;r.high=fmax(hot,r.high);r.low=fmin(cold,r.low);
  if(out&&(n+1)%sub==0){
   Data &v=out[n/sub];v.t=(n+1)*dt;v.hot=hot-273.15;v.cold=cold-273.15;
   v.filmLost=r.loss;v.liquid=r.liquid;v.gaseous=r.vaporDelta;v.heatOut=qout;v.evapW=he;v.condW=hc;
   for(int i=0;i<N;i++)v.profile[i]=x[i].vapor*1000./V;
  }
 }
 return r;
}
}
