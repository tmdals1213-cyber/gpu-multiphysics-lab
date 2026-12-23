#include "elastic3.cuh"
#include "plate_bc.h"
using Record=solid5::Stats;
// Iteration count is a stopping diagnostic. Compare converged physical fields
// without requiring equal floating-point iteration paths on CPU and CUDA.
inline double difference(const Record &a,const Record &b){
 REQUIRE(a.steps>0&&a.steps<=400&&b.steps>0&&b.steps<=400);
 REQUIRE(a.res<1.e-7&&b.res<1.e-7);
 const double x[]={a.topC,a.disp,a.vm,a.res,a.analytical,a.heat,a.average};
 const double y[]={b.topC,b.disp,b.vm,b.res,b.analytical,b.heat,b.average};
 double err=0.;
 for(int i=0;i<7;i++){
  REQUIRE(std::isfinite(x[i])&&std::isfinite(y[i]));
  err=max(err,fabs(x[i]-y[i])/(1.+fabs(y[i])));
 }
 if(a.steps!=b.steps)printf("iteration paths CUDA %.0f CPU %.0f residual %.4g %.4g field difference %.5g\n",a.steps,b.steps,a.res,b.res,err);
 return err;
}
using Data=solid5::Node;
constexpr int cases=24,points=solid5::N;
FN solid5::Model material(int i){
 return {70.e9,.33,23.e-6,295.15,(i%6==0)?0:(i%6==1)?2:1};
}
FN Record calc(int i,Data *rows){
 auto b=material(i);double T[points],delta=0.;
 if(b.restraint==1){
   double a=0.,s=0.,c=0.;loadBC(i%6-2,a,s,c);
   // The same temperature field may load materials with different expansion.
   b.alpha*=1.+.1*(i/6);
   delta=solid5::temperature(T,a,s,c);
 }else for(double &t:T)t=b.reference+10.*(1+i/6);
 auto v=solid5::displacement(b,T,rows);
 v.heat=delta;return v;
}
void unit(){
 Data a[points];double T[points];auto b=material(0);
 for(double &v:T)v=b.reference;
 auto test=solid5::displacement(b,T,a);
 REQUIRE(test.vm==0.&&test.disp==0.&&test.res==0.);
}
void verify(const std::vector<Record>&r,const std::vector<Data>&u,FILE *fp){
 double residual=0.,patch=0.,stress=0.,heat=0.;
 for(int i=0;i<cases;i++){
  auto v=r[i];auto b=material(i);
  REQUIRE(v.topC>22.&&v.disp>0.&&v.steps>0&&v.res<1.e-7);
  if(b.restraint!=1){
   double exact=b.restraint==2?b.E*b.alpha*10*(i/6+1)/1.e6:0.;
   stress=max(stress,fabs(v.vm-exact));
   patch=max(patch,v.analytical);
  }
  residual=max(residual,v.res);heat=max(heat,v.heat);
 }
 REQUIRE(stress<1.e-4&&patch<1.e-5&&heat<1.e-8);
 fprintf(fp,"mode,t,x_mm,y_mm,z_mm,T_C,ux_um,uy_um,uz_um,node_mises_MPa\n");
 for(int i=2;i<=5;i++)for(int j=0;j<points;j++){
  auto &a=u[i*points+j];fprintf(fp,"%d,%d,%.4f,%.4f,%.4f,%.6f,%.9f,%.9f,%.9f,%.8f\n",i>=4,i%2?130:70,a.x,a.y,a.z,a.T,a.ux,a.uy,a.uz,a.meanVm);
 }
 printf("METRICS residual=%.6g displacement_error_um=%.8g stress_error_MPa=%.8g heat=%.6g fixed_um=%.7g controlled_um=%.7g fixed_mpa=%.7g controlled_mpa=%.7g\n",residual,patch,stress,heat,r[3].disp,r[5].disp,r[3].vm,r[5].vm);
}
