#include "controlled_bridge.cuh"
using Record=control5::Result;
using Data=control5::Row;
constexpr int cases=64,points=600;
FN Record calc(int i,Data *r){return control5::run(control5::config(i),5,r);}
void unit(){
 auto c=control5::config(1);c.high=c.low;
 Data x[points];Record u=control5::run(c,5,x);
 REQUIRE(u.peak>22.&&u.commandSpan<1.e-9);
 for(auto &w:x)REQUIRE(fabs(w.pa-w.pb)<1.e-7&&fabs(w.cross)<1.e-8);
}
void verify(const std::vector<Record>&r,const std::vector<Data>&x,FILE *file){
 double E=0.,M=0.,H=0.,halved=0.;
 for(int i=0;i<cases;i++){
  auto v=r[i];REQUIRE(v.peak>22&&v.work>0.&&v.energy<1.e-7&&v.mass<1.e-13);
  E=max(E,v.energy);M=max(M,v.mass);H=max(H,v.head);
  if(i%2)REQUIRE(v.minCross<0&&v.maxCross>0&&v.commandSpan>0.);
  else REQUIRE(v.commandSpan==0.&&fabs(v.minCross)<1.e-14&&fabs(v.maxCross)<1.e-14);
 }
 fprintf(file,"mode,t,plateA_C,plateB_C,A_Lmin,B_Lmin,bypass_Lmin,total_Lmin,pump,valveA,valveB,hydraulic_W,return_C\n");
 for(int i:{6,7}){
  Data ref[points];REQUIRE(control5::run(control5::config(i),10,ref).peak>22.);
  for(int j=0;j<points;j++){
   auto a=x[i*points+j];halved=max(halved,max(fabs(a.pa-ref[j].pa),fabs(a.pb-ref[j].pb)));
   fprintf(file,"%d,%.2f,%.8f,%.8f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f\n",i%2,a.t,a.pa,a.pb,a.qA,a.qB,a.cross,a.flow,a.rpm,a.valveA,a.valveB,a.hydraulic,a.tempReturn);
  }
 }
 printf("METRICS fixed=%.8f controlled=%.8f work0=%.6g work1=%.6g energy=%.7g flow=%.7g pressure=%.7g half=%.7g\n",
    r[6].peak,r[7].peak,r[6].work,r[7].work,E,M,H,halved);
}
