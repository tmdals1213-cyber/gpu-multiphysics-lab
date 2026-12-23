#pragma once
#include "../src/controlled_bridge.cuh"
#include "../src/batch.h"
// Normalized inputs x,y in [-1,1] span the calibration rectangle only.
namespace emulator {
struct Point {double peak,work;};
LAB_FN inline bool source(double x,double y,Point& z){
    if(!(fabs(x)<=1&&fabs(y)<=1))return false;
    auto c=control5::config(0);
    c.high=442.5+52.5*x;c.loss=1.3+.3*y;
    auto a=control5::run(c,5,nullptr);
    if(!(a.energy<1.e-7 && a.peak>22. && a.work>0.))return false;
    z={a.peak,a.work};return true;
}
inline void features(double x,double y,double (&z)[6]){
    z[0]=1.;z[1]=x;z[2]=y;z[3]=x*x;z[4]=x*y;z[5]=y*y;
}
struct Quadratic {
    double temp[6],power[6];
    bool fit(const Point (&training)[25]){
        double a[6][7]={},b[6][7]={};
        for(int n=0;n<25;n++){
            double p[6];features(.5*(n%5)-1.,.5*(n/5)-1.,p);
            for(int i=0;i<6;i++){
                for(int j=0;j<6;j++){a[i][j]+=p[i]*p[j];b[i][j]+=p[i]*p[j];}
                a[i][6]+=p[i]*training[n].peak;b[i][6]+=p[i]*training[n].work;
            }
        }
        return circuit::linear(a,temp)&&circuit::linear(b,power);
    }
    bool predict(double x,double y,Point& z)const{
        if(!(fabs(x)<=1. && fabs(y)<=1.))return false;
        double p[6];features(x,y,p);z={};
        for(int i=0;i<6;i++){z.peak+=temp[i]*p[i];z.work+=power[i]*p[i];}
        return std::isfinite(z.peak)&&std::isfinite(z.work);
    }
};
}
