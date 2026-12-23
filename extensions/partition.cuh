#pragma once
#include "../src/batch.h"
#include <algorithm>
#include <vector>
// Two 1D subdomains with one ghost on each side, insulated outer ends.
// Copy only the two interface values before advancing either subdomain.
namespace split1 {
LAB_FN inline double diffuse(const double* a,int i,double r){
    return a[i]+r*((a[i-1]-a[i])+(a[i+1]-a[i]));
}
inline bool valid(int n,int k,double r){return k>=2&&n-k>=2&&r>=0.&&r<=.5;}
struct Segment {
    int n;
    std::vector<double> a,b;
    Segment(const double* x,int count):n(count),a(n+2),b(n+2){std::copy(x,x+n,a.begin()+1);}
    void run(double l,double r,double f){
        a[0]=l;a[n+1]=r;
        for(int i=1;i<=n;i++)b[i]=diffuse(a.data(),i,f);
        a.swap(b);
    }
};
#ifdef __CUDACC__
static __global__ void next(const double* a,double* b,int n,double l,double r,double f){
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=n)return;
    double x=a[j],lo=j?a[j-1]:l,hi=j+1<n?a[j+1]:r;
    b[j]=x+f*((lo-x)+(hi-x));
}
struct Device {
    int n,gpu;double *a,*b;
    void select(){CHECK_LAB(cudaSetDevice(gpu)==cudaSuccess);}
    Device(const double* x,int count,int id):n(count),gpu(id){
        select();
        CHECK_LAB(cudaMalloc(&a,n*sizeof(double))==cudaSuccess);
        CHECK_LAB(cudaMalloc(&b,n*sizeof(double))==cudaSuccess);
        CHECK_LAB(cudaMemcpy(a,x,n*sizeof(double),cudaMemcpyHostToDevice)==cudaSuccess);
    }
    Device(const Device&)=delete;
    Device& operator=(const Device&)=delete;
    void read(double* t,int i,int count){
        select();CHECK_LAB(cudaMemcpy(t,a+i,count*sizeof(double),cudaMemcpyDeviceToHost)==cudaSuccess);
    }
    double at(int i){double v;read(&v,i,1);return v;}
    void run(double l,double r,double f){
        select();next<<<(n+63)/64,64>>>(a,b,n,l,r,f);
        CHECK_LAB(cudaGetLastError()==cudaSuccess);std::swap(a,b);
    }
    ~Device(){select();CHECK_LAB(cudaFree(a)==cudaSuccess&&cudaFree(b)==cudaSuccess);}
};
#endif
}
