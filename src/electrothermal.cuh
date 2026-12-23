#pragma once
#include "network.cuh"

// Small, connected DC networks. One thermal control volume per electrical
// node. Node 0 sinks the current injected at node N-1 and sets V=0.
// All input SI. No mechanical closure, contact area or AC model is implied.
namespace electro {
struct Cell { double cap, ua; }; // J/K, W/K to a common environment
struct Joint {
    int a,b;
    double r0, alpha, g, fraction;
    // ohm at reference K, 1/K, thermal W/K, fraction of Joule heat to a
};
template<int N,int M> struct Field {
    double volts[N],amps[M],watts[N],terminal,load,kcl;
};
template<int N> FN void link(double (&a)[N][N+1],int i,int j,double g){
    a[i][i]+=g; a[j][j]+=g; a[i][j]-=g; a[j][i]-=g;
}
template<int N,int M>
FN bool dc(const Joint (&edges)[M],const double (&T)[N],double ref,double I,Field<N,M>& out){
    static_assert(N>=2 && M>=1,"need an electrical path");
    double a[N][N+1]={},y[M],net[N]={};
    bool reached[N]={}; reached[0]=true;
    if(!(ref>0 && ref<1e5 && fabs(I)<1e12))return false;
    for(int i=0;i<N;i++)if(!(T[i]>0 && T[i]<1e5))return false;
    for(int k=0;k<M;k++){
        auto e=edges[k]; int i=e.a,j=e.b;
        if(i<0||j<0||i>=N||j>=N||i==j||!(e.g>=0&&e.g<1e16&&e.r0>0&&
            e.fraction>=0&&e.fraction<=1))return false;
        double r=e.r0*(1.+e.alpha*(.5*(T[i]+T[j])-ref));
        if(!(r>1e-16 && r<1e16))return false;
        y[k]=1./r;
        link(a,i,j,y[k]);
    }
    // Reject floating subnetworks even at zero drive.
    for(int n=0;n<N-1;n++)for(const Joint& e:edges)
        if(reached[e.a]||reached[e.b])reached[e.a]=reached[e.b]=true;
    for(bool b:reached)if(!b)return false;
    for(int j=0;j<N;j++)a[0][j]=a[j][0]=0.;
    a[0][0]=1.; a[N-1][N]=I;
    Field<N,M> h{};
    if(!circuit::linear(a,h.volts))return false;
    h.terminal=h.volts[N-1]*I;
    for(int k=0;k<M;k++){
        auto e=edges[k]; double dv=h.volts[e.a]-h.volts[e.b];
        double q=dv*y[k],w=dv*q;
        h.amps[k]=q; h.load+=w;
        net[e.a]+=q; net[e.b]-=q;
        h.watts[e.a]+=e.fraction*w;
        h.watts[e.b]+=(1.-e.fraction)*w;
    }
    net[0]+=I; net[N-1]-=I;
    for(double v:net)h.kcl=fmax(h.kcl,fabs(v));
    if(!(h.kcl<=1e-9*(1+fabs(I)) && fabs(h.load-h.terminal)<=1e-9*(1+h.load)))return false;
    out=h;
    return true;
}
struct Audit {double watts,kcl,power_error,heat_error;};
// Backward Euler heat balance, fixed-point electrical update. On failure
// leave the previous accepted state untouched. Re-evaluate at the accepted T.
template<int N,int M>
FN bool advance(const Joint (&edges)[M],const Cell (&c)[N],double Tref,double env,
                double I,double dt,double (&T)[N],Audit& check){
    if(!(dt>0 && dt<1e12 && env>0 && env<1e5))return false;
    double x[N];
    for(int i=0;i<N;i++){
        if(!(c[i].cap>0 && c[i].cap<1e20 && c[i].ua>=0 && c[i].ua<1e16))return false;
        x[i]=T[i];
    }
    for(int iter=0;iter<40;iter++){
        Field<N,M> h;
        if(!dc(edges,x,Tref,I,h))return false;
        double a[N][N+1]={},u[N];
        for(int i=0;i<N;i++){
            a[i][i]=c[i].cap/dt+c[i].ua;
            a[i][N]=c[i].cap/dt*T[i]+c[i].ua*env+h.watts[i];
        }
        for(auto e:edges)link(a,e.a,e.b,e.g);
        if(!circuit::linear(a,u))return false;
        double change=0;
        for(int i=0;i<N;i++){change=fmax(change,fabs(x[i]-u[i]));x[i]=u[i];}
        if(change>1e-10)continue;
        if(!dc(edges,x,Tref,I,h))return false;
        double residual[N],err=0;
        for(int i=0;i<N;i++)residual[i]=c[i].cap*(x[i]-T[i])/dt+c[i].ua*(x[i]-env)-h.watts[i];
        for(auto e:edges){
            double q=e.g*(x[e.a]-x[e.b]);
            residual[e.a]+=q;residual[e.b]-=q;
        }
        for(double r:residual){if(!(fabs(r)<1e-8*(1+h.load)))return false;err=fmax(err,fabs(r));}
        check={h.load,h.kcl,fabs(h.load-h.terminal),err};
        for(int i=0;i<N;i++)T[i]=x[i];
        return true;
    }
    return false;
}
} // namespace electro
