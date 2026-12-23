#pragma once
#include "../src/batch.h"
// Uniform 2D Dirichlet Poisson operator on the unit square.
// n intervals per side, (n+1)^2 nodes, stored RHS = h^2*f.
namespace mg {
enum Action {clear,red,black,restrict_residual,prolongate};
struct Patch {int n;double *u,*rhs;};
LAB_FN inline double adj(const Patch& g,int k){
    return g.u[k-1]+g.u[k+1]+g.u[k-g.n-1]+g.u[k+g.n+1];
}
LAB_FN inline double residual(const Patch& g,int k){
    return g.rhs[k]+adj(g,k)-4.*g.u[k];
}
LAB_FN inline void node(Action op,Patch dst,Patch src,int i){
    int n=dst.n,s=n+1;
    if(i>=s*s)return;
    int x=i%s,y=i/s;
    if(op==clear){dst.u[i]=0.;return;}
    if(!x||!y||x==n||y==n)return;
    if(op==red||op==black){
        if(((x+y)&1)==(op==black))dst.u[i]=.25*(dst.rhs[i]+adj(dst,i));
    }else if(op==restrict_residual){
        double r=0.;
        for(int b=-1;b<=1;b++)for(int a=-1;a<=1;a++)
            r+=(a?.5:1.)*(b?.5:1.)*residual(src,(2*y+b)*(src.n+1)+2*x+a);
        dst.rhs[i]=r;  // 4 times full weighting for the new h^2
    }else{
        int w=src.n+1,k=(y/2)*w+x/2,p=x%2,q=(y%2)*w;
        dst.u[i]+=.25*(src.u[k]+src.u[k+p]+src.u[k+q]+src.u[k+p+q]);
    }
}
#ifdef __CUDACC__
static __global__ void sweep(Action op,Patch dest,Patch src){
    node(op,dest,src,blockIdx.x*blockDim.x+threadIdx.x);
}
#endif
inline bool size_ok(int n){return n>=2&&n<=8192&&(n&(n-1))==0;}
inline void apply(Action op,Patch d,Patch s,bool gpu){
    int count=(d.n+1)*(d.n+1);
#ifdef __CUDACC__
    if(gpu){
        sweep<<<(count+127)/128,128>>>(op,d,s);
        CHECK_LAB(cudaGetLastError()==cudaSuccess);return;
    }
#endif
    CHECK_LAB(!gpu);
    for(int i=0;i<count;i++)node(op,d,s,i);
}
inline void smooth(Patch p,bool gpu){
    for(int j=0;j<2;j++){apply(red,p,p,gpu);apply(black,p,p,gpu);}
}
inline void cycle(Patch *levels,bool gpu){
    auto f=levels[0];
    if(f.n==2){apply(red,f,f,gpu);return;}
    auto c=levels[1];
    smooth(f,gpu);
    apply(clear,c,c,gpu);apply(restrict_residual,c,f,gpu);
    cycle(levels+1,gpu);
    apply(prolongate,f,c,gpu);smooth(f,gpu);
}
}
