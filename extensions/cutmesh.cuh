#pragma once
#include "../src/batch.h"
// Square Cartesian cells clipped by the half-plane a*x+b*y<=c.
// The open polygon supplies conservative area, affine moments and wall length.
namespace cut {
struct Pt { double x,y; };
struct Plane {double a,b,c; LAB_FN double d(Pt p)const{return a*p.x+b*p.y-c;}};
struct Measure {double area,mx,my,wall,div,closure;};
LAB_FN inline bool clip(double x,double y,double h,Plane f,Measure& o){
    if(!(h>0&&h<=1.&&fabs(x)<=1&&fabs(y)<=1&&fabs(f.c)<1.e5&&
         hypot(f.a,f.b)>1.e-6&&hypot(f.a,f.b)<1.e4))return false;
    Pt s[4]={{x,y},{x+h,y},{x+h,y+h},{x,y+h}},p[8];
    int n=0;
    for(int i=0;i<4;i++){
        Pt a=s[i],b=s[(i+1)%4];double u=f.d(a),v=f.d(b);
        if(u<=0)p[n++]=a;
        if((u<0&&v>0)||(u>0&&v<0)){
            double r=u/(u-v);
            p[n++]={a.x+r*(b.x-a.x),a.y+r*(b.y-a.y)};
        }
    }
    Measure m{};double ox=0.,oy=0.;
    if(n>=3)for(int i=0;i<n;i++){
        Pt a=p[i],b=p[(i+1)%n]; double z=a.x*b.y-b.x*a.y;
        double nx=b.y-a.y,ny=a.x-b.x;
        m.area+=.5*z;m.mx+=(a.x+b.x)*z/6.;m.my+=(a.y+b.y)*z/6.;
        if(fabs(f.d(a))<1e-12&&fabs(f.d(b))<1e-12)m.wall+=hypot(nx,ny);
        ox+=nx;oy+=ny;
        // Outward flux of (2x+y, x+y), divergence 3.
        m.div+=.5*((2.*(a.x+b.x)+a.y+b.y)*nx+(a.x+b.x+a.y+b.y)*ny);
    }
    m.closure=hypot(ox,oy);
    if(!(m.area>=-1e-14&&m.area<=h*h+1e-14))return false;
    o=m;return true;
}
// Recursively split only cut cells. Each stack entry contains cell geometry.
struct Leaf {double x,y,h;int level;};
LAB_FN inline bool refine(Plane f,int depth,Measure &total,int &leaves){
    if(depth<0||depth>7)return false;
    Leaf pending[24]={{0.,0.,1.,0}};int top=1;leaves=0;total={};
    while(top){
        Leaf t=pending[--top];Measure a;
        if(!clip(t.x,t.y,t.h,f,a))return false;
        if(a.area>1.e-13 && a.area<t.h*t.h-1.e-13 && t.level<depth){
            double d=t.h*.5;
            for(int j=0;j<4;j++)pending[top++]={t.x+(j%2)*d,t.y+(j/2)*d,d,t.level+1};
        }else{
            leaves++;total.area+=a.area;total.mx+=a.mx;total.my+=a.my;
            total.div+=a.div;total.wall+=a.wall;total.closure=fmax(total.closure,a.closure);
        }
    }
    return true;
}
}
