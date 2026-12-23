#include "vapor_duct.cuh"
using Record=vapor5::Result;
using Data=vapor5::Data;
constexpr int cases=32,points=180;
V5 Record calc(int i,Data *r){return vapor5::run(i,50,r);}
void unit(){
 using namespace vapor5;
 Cell eq{V*sat(295.15),2.e-5,295.15};
 REQUIRE(fabs(interfaceStep(eq,eq.vapor,.01,4.,0.,0.,0.))<1.e-15);
 Cell dry{0.,1.e-9,320.};
 REQUIRE(interfaceStep(dry,0.,1.,30.,0.,0.,0.)>0.&&dry.film==0.&&dry.vapor==1.e-9);
 Cell wet{2.e-6,0.,290.15};
 REQUIRE(interfaceStep(wet,wet.vapor,.05,10.,0.,0.,0.)<0.&&wet.film>0&&wet.T>290.15);
 Cell x[N]={};double m[N];x[0].vapor=1.;
 REQUIRE(move(x,m,1.,0.)&&m[1]==1.&&m[0]==0.);
 REQUIRE(move(x,m,-1.,0.)&&m[N-1]==1.&&m[0]==0.);
 REQUIRE(!move(x,m,.98,.02));
}
void verify(const std::vector<Record>&r,const std::vector<Data>&x,FILE *fp){
 double E=0.,M=0.,sym=0.;
 for(int i=0;i<cases;i++){
  auto a=r[i];REQUIRE(a.liquid>0.&&a.loss>0.&&a.loss<=480.001&&a.high>295.15&&a.low>250.);
  REQUIRE(fabs(a.loss-a.liquid-a.vaporDelta)<1.e-5);
  E=max(E,a.energy);M=max(M,a.mass);sym=max(sym,fabs(a.liquid-r[i^4].liquid));
 }
 REQUIRE(E<1.e-7&&M<1.e-9&&sym<1.e-5);
 int id=18;auto a=r[id],b=vapor5::run(id,100,nullptr);
 REQUIRE(b.liquid>0);
 fprintf(fp,"t,hot_C,cold_C,hot_loss_mg,cold_gain_mg,gas_delta_mg,reject_W,evaporate_W,condense_W");
 for(int i=0;i<vapor5::N;i++)fprintf(fp,",v%d",i);
 for(int j=0;j<points;j++){
  auto y=x[id*points+j];
  fprintf(fp,"\n%.1f,%.7f,%.7f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f",y.t,y.hot,y.cold,y.filmLost,y.liquid,y.gaseous,y.heatOut,y.evapW,y.condW);
  for(double f:y.profile)fprintf(fp,",%.7f",f);
 }
 fprintf(fp,"\n");
 printf("METRICS loss=%.8g condensed=%.8g remaining=%.8g mass=%.6g energy=%.6g reverse=%.6g half=%.6g\n",a.loss,a.liquid,a.vaporDelta,M,E,sym,fabs(a.liquid-b.liquid));
}
