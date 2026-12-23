#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cstring>
using std::max;
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define CK(call) do{auto _err=(call);if(_err!=cudaSuccess){fprintf(stderr,"%s\n",cudaGetErrorString(_err));exit(5);}}while(0)
#endif
#define REQUIRE(test) do{if(!(test)){fprintf(stderr,"TEST FAILURE line %d: %s\n",__LINE__,#test);exit(4);}}while(0)
#if LAB==1
#include "control_check.h"
#elif LAB==2
#include "vapor_check.h"
#elif LAB==3
#include "elastic_check.h"
#else
#error unknown LAB
#endif
#ifdef __CUDACC__
__global__ void evaluate(Record *out,Data *trace){
 int i=blockDim.x*blockIdx.x+threadIdx.x;
 if(i<cases)out[i]=calc(i,trace+i*points);
}
#endif
template<class D> double difference(const D &a,const D &b){
 static_assert(sizeof(D)%sizeof(double)==0,"double-only fields");
 double x[sizeof(D)/sizeof(double)],y[sizeof(D)/sizeof(double)];
 std::memcpy(x,&a,sizeof(D));std::memcpy(y,&b,sizeof(D));
 double e=0;
 for(unsigned i=0;i<sizeof(x)/sizeof(double);i++){
  REQUIRE(std::isfinite(x[i])&&std::isfinite(y[i]));
  e=max(e,fabs(x[i]-y[i])/(1.+fabs(y[i])));
 }
 return e;
}
int main(){
 std::vector<Record> r(cases);
 std::vector<Data> tr(points*cases);
 unit();
#ifdef __CUDACC__
 Record *d;Data *y;
 CK(cudaMalloc(&d,cases*sizeof(Record)));CK(cudaMalloc(&y,points*cases*sizeof(Data)));
 CK(cudaMemset(y,0,points*cases*sizeof(Data)));
 evaluate<<<(cases+31)/32,32>>>(d,y);CK(cudaGetLastError());
 CK(cudaMemcpy(r.data(),d,cases*sizeof(Record),cudaMemcpyDeviceToHost));
 CK(cudaMemcpy(tr.data(),y,points*cases*sizeof(Data),cudaMemcpyDeviceToHost));
 CK(cudaFree(y));CK(cudaFree(d));
 const char *backend="CUDA";
#else
 for(int i=0;i<cases;i++)r[i]=calc(i,&tr[points*i]);
 const char *backend="CPU";
#endif
 double err=0.;
 for(int i=0;i<cases;i++){
  std::vector<Data> cpu(points);
  auto v=calc(i,cpu.data());
  err=max(err,difference(v,r[i]));
  for(int k=0;k<points;k++)err=max(err,difference(tr[i*points+k],cpu[k]));
 }
 printf("compare %.9g\n",err);
 REQUIRE(err<2.e-6);
 FILE *f=fopen("trace.csv","w");REQUIRE(f);
 verify(r,tr,f);REQUIRE(!fclose(f));
 printf("CHECKED %s lab=%d cases=%d points=%d error=%.12g\n",backend,LAB,cases,points,err);
}
