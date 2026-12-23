#include "euler.cuh"
#include <algorithm>
using namespace gas1;
// Exact density in a Sod tube from matching the left rarefaction and
// right shock wave curves. This reference is independent of the flux code.
static double exact(double xi){
    const double dl=1.,dr=.125,pl=1.,pr=.1,c=sqrt(gm*pl/dl),b=(gm-1.)/(gm+1.);
    double l=pr,h=pl;
    for(int i=0;i<60;i++){
        double p=.5*(l+h);
        double u=2*c/(gm-1.)*(1.-pow(p/pl,(gm-1.)/(2*gm)));
        double v=(p-pr)*sqrt(2./((gm+1.)*dr*(p+b*pr)));
        if(u>v)l=p;else h=p;
    }
    double p=.5*(l+h),cs=c*pow(p/pl,(gm-1.)/(2*gm)),u=2*(c-cs)/(gm-1.);
    double jump=sqrt(((gm+1.)*p+(gm-1.)*pr)/(2.*dr));
    if(xi<=-c)return dl;
    if(xi<u-cs)return dl*pow((2*c-(gm-1.)*xi)/((gm+1.)*c),2./(gm-1.));
    if(xi<u)return dl*pow(p/pl,1./gm);
    if(xi<jump)return dr*(p/pr+b)/(1.+b*p/pr);
    return dr;
}
static double balance=0.,parity=0.;
static double solve(int n,bool reverse,bool uniform){
    std::vector<U> a(n),q(n);double ratio=.2;
    U target{};
    for(int j=0;j<n;j++){
        a[j]=uniform?state(.7,.2,.5):((j<n/2)!=reverse?state(1.,0.,1.):state(.125,0.,.1));
        target.d+=a[j].d;target.m+=a[j].m;target.e+=a[j].e;
    }
#ifdef __CUDACC__
    U *p,*r;size_t bytes=n*sizeof(U);std::vector<U> gpu(n);
    CHECK_LAB(cudaMalloc(&p,bytes)==cudaSuccess&&cudaMalloc(&r,bytes)==cudaSuccess);
    CHECK_LAB(cudaMemcpy(p,a.data(),bytes,cudaMemcpyHostToDevice)==cudaSuccess);
#endif
    for(int k=0;k<n;k++){
        U lo=flux(a.front()),hi=flux(a.back());
        target.d+=ratio*(lo.d-hi.d);target.m+=ratio*(lo.m-hi.m);target.e+=ratio*(lo.e-hi.e);
        for(int j=0;j<n;j++)CHECK_LAB(update(a.data(),n,j,ratio,q[j]));
        a.swap(q);
#ifdef __CUDACC__
        march<<<(n+63)/64,64>>>(p,r,n,ratio);CHECK_LAB(cudaGetLastError()==cudaSuccess);
        std::swap(p,r);
        if((k+1)%16==0||k+1==n){
            CHECK_LAB(cudaMemcpy(gpu.data(),p,bytes,cudaMemcpyDeviceToHost)==cudaSuccess);
            for(int j=0;j<n;j++){
                U v=gpu[j],u=a[j];CHECK_LAB(ok(v));
                parity=fmax(parity,fabs(v.d-u.d)+fabs(v.m-u.m)+fabs(v.e-u.e));
            }
        }
#endif
    }
#ifdef __CUDACC__
    CHECK_LAB(cudaFree(p)==cudaSuccess&&cudaFree(r)==cudaSuccess);a.swap(gpu);
#endif
    double err=0.;
    for(int i=0;i<n;i++){
        U v=a[i];target.d-=v.d;target.m-=v.m;target.e-=v.e;
        double xi=((i+.5)/n-.5)/.2;
        err+=fabs(v.d-(uniform?.7:exact(reverse?-xi:xi)))/n;
    }
    balance=fmax(balance,(fabs(target.d)+fabs(target.m)+fabs(target.e))/n);
    return err;
}
int main(){
    U v[2]={state(1.,0.,1.),state(1.,0.,1.)},o{};
    CHECK_LAB(!update(v,2,0,1.,o)); v[1].e=-1.;CHECK_LAB(!update(v,2,0,.2,o));
    CHECK_LAB(solve(32,false,true)<1.e-13);
    double e1=solve(100,false,false),e2=solve(200,false,false),e3=solve(400,false,false);
    double rev=solve(200,true,false);
    CHECK_LAB(e1>e2&&e2>e3&&e3<.02&&fabs(e2-rev)<1.e-12&&balance<1.e-10&&parity<1.e-8);
    std::printf("METRICS L1_100=%.7g L1_200=%.7g L1_400=%.7g conserved=%.5g\n",e1,e2,e3,balance);
#ifdef __CUDACC__
    std::printf("CUDA comparison max_normalized=%.8g\n",parity);
#endif
    std::printf("VERIFIED euler cases=5\n");
}
