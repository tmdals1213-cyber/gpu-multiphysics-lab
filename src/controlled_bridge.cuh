#pragma once
#include "network.cuh"
// A two-plate bridge with a common pump. The branches share an open cross-pipe.
// Commands are applied to the next hydraulic solve; the sensor buffer is physical-time based.
namespace control5 {
struct Row {double t,pa,pb,qA,qB,cross,flow,rpm,valveA,valveB,hydraulic,tempReturn;};
struct Result {double peak,energy,mass,head,minCross,maxCross,work,commandSpan,finishA,finishB;};
struct Settings {double high,low,target,ambient,loss,dp;bool controlled;};
FN inline Settings config(int id){
 int n=id/2;
 return {390.+(n%4)*35.,170.+(n/4%2)*35.,310.15,295.15,1.+.2*(n/8%4),52000.,bool(id%2)};
}
FN inline Result run(Settings c,int sub,Row *trace){
 const double dt=.25/sub,R=2.4e8,K=2.e12;
 circuit::Link pipe[6]={{0,1,{.8e8,.8e12},0,true},
  {1,2,{R,K},0,true},{2,0,{R,K},0,true},{1,3,{R,K},0,true},
  {3,0,{R,K},0,true},{2,3,{R,K},0,true}};
 const double air=c.ambient;
 circuit::Node v[4]={{740.,40.,3.,80.,0.,air,air},{200.,20.,2.,0.,0.,air,air},
    {110.,240.,52.,0.,0.,air,air},{110.,240.,52.,0.,0.,air,air}};
 loop::Delay<2> senseA,senseB;senseA.reset(air);senseB.reset(air);
 loop::Controller pump{.036,.004,.007,.68,.35,1.,1.,0.,air,0.};
 loop::Controller trim{.06,.003,.01,0.,-.33,.33,1.,0.,0.,0.};
 double speed=.68,split=0.,p[4]={},q[6]={},heat=0.,sink=0.;
 Result a{};a.minCross=1.;a.maxCross=-1.;
 for(int k=0;k<600;k++){
  double t=.25*k;
  double A=senseA.push(v[2].solidK),B=senseB.push(v[3].solidK);
  if(c.controlled){
   double u=pump.sample(fmax(A,B),c.target,.25),z=trim.sample(A-B,0.,.25);
   speed+=(u-speed)*(-expm1(-.25/1.3));split+=(z-split)*(-expm1(-.25/.8));
  }
  double va=.65+split,vb=.65-split;
  pipe[0].source=c.dp*speed*speed;
  pipe[1].loss.b=c.loss*K/(va*va);pipe[3].loss.b=c.loss*K/(vb*vb);
  auto r=circuit::solve(pipe,p,q);
  if(!r.valid||q[0]<=0.||va<.3||vb<.3||va>1.||vb>1.)return {};
  a.mass=fmax(r.maxMass_m3s,a.mass);a.head=fmax(r.maxDrop_Pa,a.head);
  a.commandSpan=fmax(a.commandSpan,fabs(split));
  a.minCross=fmin(a.minCross,q[5]);a.maxCross=fmax(a.maxCross,q[5]);
  bool highA=t<75.;
  v[2].watts=t<15.||t>=135.?c.low:(highA?c.high:c.low);
  v[3].watts=t<15.||t>=135.?c.low:(highA?c.low:c.high);
  double watts=(p[1]-p[0])*q[0];a.work+=watts*.25;
  for(int j=0;j<sub;j++){
   double removed;
   if(!circuit::energy(pipe,q,v,loop::rCp,air,dt,removed))return {};
   heat+=dt*(v[2].watts+v[3].watts);sink+=dt*removed;
   double stored=0.;for(auto &b:v)stored+=b.waterC*(b.waterK-air)+b.solidC*(b.solidK-air);
   a.energy=fmax(a.energy,fabs(heat-sink-stored)/heat);
   a.peak=fmax(a.peak,fmax(v[2].solidK,v[3].solidK)-273.15);
  }
  if(trace)trace[k]={t+.25,v[2].solidK-273.15,v[3].solidK-273.15,q[1]*6e4,q[3]*6e4,q[5]*6e4,
            q[0]*6e4,speed,va,vb,watts,v[0].waterK-273.15};
 }
 a.finishA=v[2].solidK;a.finishB=v[3].solidK;
 return a;
}
}
