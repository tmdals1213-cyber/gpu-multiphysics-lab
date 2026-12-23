#pragma once
#include "../src/batch.h"
// Linear acoustics in a sealed tube with one spring-mounted end wall.
// The end mass and adjacent fluid half-volume share a displacement and
// velocity. Compression loads the piston and the moving wall changes pressure.
namespace fsi {
struct Tube {double L,A,rho,c,M,K;};
template<int N> struct State {
    double x[N+1],v[N+1];
    LAB_FN double pressure(Tube p,int i) const {
        return p.rho*p.c*p.c*N*(x[i]-x[i+1])/p.L;
    }
    LAB_FN double mass(Tube p,int j)const{
        double m=p.rho*p.A*p.L/N;
        return j==N?p.M+.5*m:m;
    }
    LAB_FN double force(Tube p,int j)const{
        return p.A*pressure(p,j-1)-(j==N?p.K*x[N]:p.A*pressure(p,j));
    }
    LAB_FN double energy(Tube p)const{
        double twice=p.K*x[N]*x[N];
        for(int j=1;j<=N;j++)twice+=mass(p,j)*v[j]*v[j]+
            p.A*pressure(p,j-1)*(x[j-1]-x[j]);
        return .5*twice;
    }
    LAB_FN bool advance(Tube p,double dt){
        if(!(p.L>0&&p.A>0&&p.c>0&&p.rho>0&&p.M>0&&p.K>=0&&
             dt>0&&dt*p.c*N<=.8*p.L&&dt*dt*p.K<=.64*p.M))return false;
        for(int j=1;j<=N;j++)v[j]+=.5*dt*force(p,j)/mass(p,j);
        for(int j=1;j<=N;j++)x[j]+=dt*v[j];
        for(int j=1;j<=N;j++)v[j]+=.5*dt*force(p,j)/mass(p,j);
        return true;
    }
};
} // namespace fsi
