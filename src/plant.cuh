#pragma once
#include "fluid_loop.cuh"
namespace loop {
// Independent demonstration: heated plates and parallel recirculation with a PCM buffer.
struct Settings {bool control,pcm,elastic;double valve,airK,melting;};
struct Sample {
    double source1,source2,plate1,plate2,liquid1,liquid2,tank,airIn,airOut,returnT,hxW,
           pump,fan,flow1,flow2,dp,gap,stress,melt,pumpPower,relative;
};
struct Stats {
    double peak1,peak2,maxMelt,endMelt,minGap,maxStress,maxRe,maxResidual,maxPa,minValveFlow,op,finalT;
    int invalid;
};
FN inline Settings setting(int i){
    Settings a{true,true,true,.38,85.,310.15};
    if(i==0){a.control=false;a.pcm=false;a.elastic=false;}
    if(i==1){a.pcm=false;a.elastic=false;}
    if(i==2)a.elastic=false;
    if(i>=4){a.valve=.25+.12*((i-4)%5);a.airK=60.+20.*(((i-4)/5)%4);a.melting=307.15+3.*(((i-4)/20)%3);}
    return a;
}
FN inline Stats simulate(Settings cfg,int sub,Sample *history){
    constexpr double t0=295.15, C=220.,Cf=27.,Ct=1800.,period=.25;
    double dt=period/sub;
    Pump drive{50000.,2.4e12,{pipe(1.,.012),minor(5.,.012)}};
    Bar bar{2.e9,.0001,.08,60.e-6,1.e6,.002,t0};
    Branch branches[2]={{1.,.008,.04,.00070,.05,16.,1.,bar},
                        {1.,.008,.04,.00070,.05,16.,1.,bar}};
    Controller pc{.032,.004,.015,.51,.30,1.,1.,0,t0,0};
    Controller ac{.055,.008,.020,.52,.22,1.,1.5,0,t0,0};
    Delay<2> delayHot,delayTank;
    delayHot.reset(t0);delayTank.reset(t0);
    Phase store{.032,2000.,2300.,170000.,cfg.melting};
    double ent=store.from_T(t0),H0=ent;
    double tank=t0,hot[2]={t0,t0},fc[2]={t0,t0};
    double pin=0,pout=0,command=.58,blower=.58,s=.58,v=.58;
    Stats r={};r.minGap=1.;r.minValveFlow=1.;
    for(int k=0;k<800*sub;k++){
        double time=k*dt;
        double load[2]={time<20?120.:time<100?450.:70.,time<20?120.:time<100?270.:70.};
        double ambient=t0;
        if(k%sub==0&&cfg.control){
            command=pc.sample(delayHot.push(fmax(hot[0],hot[1])),310.15,period);
            blower=ac.sample(delayTank.push(tank),300.15,period);
        }
        s+=(command-s)*(-expm1(-dt/.7));v+=(blower-v)*(-expm1(-dt/1.1));
        branches[0].opening=(time>=45&&time<80)?cfg.valve:1.;
        Port p[2];auto network=solve(drive,s,branches,hot,cfg.elastic,p);
        if(!network.valid||!(network.total>0)||!(network.max_re<2300.)||
           !(fabs(network.misfit)<.001)){r.invalid=1;return r;}
        double gain=0;
        for(int j=0;j<2;j++){
            double mcp=rCp*p[j].q;
            double g=65.;
            fc[j]=thermal::upwind(Cf,fc[j],dt,mcp,tank,g,hot[j]);
            double heat=g*(hot[j]-fc[j]);
            hot[j]+=dt*(load[j]-heat)/C;
            gain+=mcp*(fc[j]-tank);
        }
        if(cfg.pcm)hot[0]-=store.transfer(ent,hot[0],C,28.,dt)/C;
        double cflow=rCp*network.total;
        double ret=tank+gain/cflow;
        auto hx=exchanger(cfg.airK*pow(v,.7),cflow,170.*v,ret,ambient);
        tank+=dt*(gain-hx.watts)/Ct;
        pin+=dt*(load[0]+load[1]);pout+=dt*hx.watts;
        double de=C*((hot[0]-t0)+(hot[1]-t0))+Cf*((fc[0]-t0)+(fc[1]-t0))+Ct*(tank-t0)+ent-H0;
        double rel=(de+pout-pin)/pin;
        if(!(fabs(rel)<1e-7&&tank>0&&hot[0]>0&&hot[1]>0&&fc[0]>0&&fc[1]>0)){
            r.invalid=2;return r;
        }
        double melt=store.fraction(ent);
        r.maxResidual=fmax(r.maxResidual,fabs(rel));r.maxPa=fmax(r.maxPa,fabs(network.misfit));
        r.peak1=fmax(r.peak1,hot[0]);r.peak2=fmax(r.peak2,hot[1]);r.finalT=hot[0];
        r.maxMelt=fmax(r.maxMelt,melt);r.endMelt=melt;r.minGap=fmin(r.minGap,p[0].gap);
        r.maxStress=fmax(r.maxStress,fabs(p[0].stress));r.maxRe=fmax(r.maxRe,network.max_re);
        r.op+=network.total*network.head*dt;
        if(time>=45&&time<80)r.minValveFlow=fmin(r.minValveFlow,p[0].q);
        if(history&&(k+1)%sub==0)history[k/sub]=Sample{load[0],load[1],hot[0],hot[1],fc[0],fc[1],tank,
            ambient,hx.cold_out,ret,hx.watts,s,v,p[0].q,p[1].q,network.branch_dp,p[0].gap,p[0].stress,
            melt,network.total*network.head,rel};
    }
    return r;
}
}
