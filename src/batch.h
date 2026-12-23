#pragma once
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define LAB_FN __host__ __device__
#else
#define LAB_FN
#endif
#define CHECK_LAB(x) do { if(!(x)){std::fprintf(stderr,"Check failed %s line %d\n",#x,__LINE__);std::exit(2);} } while(0)
namespace lab {
#ifdef __CUDACC__
template<class Case> __global__ void sweep(double *p,int count){
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<count)p[i*Case::width]=Case::run(i,p+i*Case::width+1)?1.:0.;
}
#endif
template<class Case> std::vector<double> batch(int count){
    constexpr int w=Case::width;
    std::vector<double> cpu(count*w,0.);
    for(int i=0;i<count;i++){
        CHECK_LAB(Case::run(i,cpu.data()+i*w+1));
        cpu[i*w]=1.;
    }
    for(double x:cpu)CHECK_LAB(std::isfinite(x));
#ifdef __CUDACC__
    std::vector<double> out(count*w,0.);
    double *p=nullptr;size_t size=out.size()*sizeof(double);
    CHECK_LAB(cudaMalloc(&p,size)==cudaSuccess);
    CHECK_LAB(cudaMemset(p,0,size)==cudaSuccess);
    sweep<Case><<<(count+31)/32,32>>>(p,count);
    CHECK_LAB(cudaGetLastError()==cudaSuccess);
    CHECK_LAB(cudaMemcpy(out.data(),p,size,cudaMemcpyDeviceToHost)==cudaSuccess);
    CHECK_LAB(cudaFree(p)==cudaSuccess);
    double max_error=0.;
    for(int i=0;i<count*w;i++){
        CHECK_LAB(std::isfinite(out[i]));
        double e=fabs(cpu[i]-out[i])/(1.+fabs(cpu[i]));
        max_error=fmax(max_error,e);
    }
    CHECK_LAB(max_error<2.e-7);
    std::printf("CUDA comparison max_normalized=%.10g\n",max_error);
    return out;
#else
    return cpu;
#endif
}
}
