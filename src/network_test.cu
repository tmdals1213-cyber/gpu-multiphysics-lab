#include "network.cuh"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define CK(x) do{auto er=(x);if(er!=cudaSuccess){printf("%s\n",cudaGetErrorString(er));exit(1);}}while(0)
#endif
using namespace circuit;
constexpr int cases=128,ticks=240;
struct Row { double t,l,r,bypass,source,plateA,plateB,returnT,balance; };
struct Result { double left,right,maxT,dP,dQ,dE,total; };
static void check(bool v){if(!v){fprintf(stderr,"verification failed\n");exit(2);}}
static void units(){
 // Exact series circuit, including reversed orientation.
 Link s[2]={{0,1,{2.e8,1.e12},22000,true},{1,0,{4.e8,2.e12},0,true}};
 double p[2]={},q[2];
 double exact=loop::evaluate({6.e8,3.e12},22000.);
 auto b=solve(s,p,q);
 check(b.valid&&fabs(q[1]-exact)<1.e-14&&fabs(q[0]-q[1])<1.e-14);
 s[1].from=0;s[1].to=1;
 check(solve(s,p,q).valid&&fabs(q[1]+exact)<1.e-14);
 s[1].open=false;
 check(solve(s,p,q).valid&&q[1]==0.&&fabs(q[0])<1.e-14);
 s[0].open=false;
 check(!solve(s,p,q).valid);
 s[0].open=true;s[0].loss.a=-1;
 check(!solve(s,p,q).valid);
 // Sealed node pair, no throughflow. One implicit solid/fluid exchange, known solution.
 Node n[2]={{10,10,10,0,0,300,330},{10,10,10,0,0,300,300}};
 double rem;q[0]=q[1]=0.;s[0].open=false;
 check(energy(s,q,n,1.,300.,1.,rem)&&fabs(n[0].waterK-310.)<1.e-9&&fabs(n[0].solidK-320.)<1.e-9);
 printf("Series, orientation, valve, invalid graph and storage tests passed\n");
}
FN Result transient(int i,int sub,Row *series){
 const double R=2.4e8,K=2.e12,air=295.15;
 Link e[6]={{0,1,{.8e8,.8e12},24000.+(i%8)*2000.,true},
   {1,2,{R,K},0,true},{2,0,{R,K},0,true},{1,3,{R,K},0,true},
   {3,0,{R,K},0,true},{2,3,{(1.+(i/8)%4)*R,K},0,true}};
 Node n[4]={{740.,40.,3.,65.,0.,air,air},{200.,20.,2.,0.,0.,air,air},
            {110.,240.,52.,0.,380.,air,air},{110.,240.,52.,0.,240.,air,air}};
 double p[4]={},q[6]={},dt=.5/sub,in=0,out=0;
 Result a{};
 for(int k=0;k<ticks*sub;k++){
  int step=k/sub;
  double mult=2.5+double(i/32);
  e[1].loss.b=K*(step>=60&&step<120?mult*mult:1.);
  e[3].loss.b=K*(step<60||step>=120?mult*mult:1.);
  // A fixed hydraulic state is reused until a valve actually changes.
  if(k==0||k==60*sub||k==120*sub){
   auto r=solve(e,p,q);
   if(!r.valid)return {};
   a.dP=fmax(a.dP,r.maxDrop_Pa);a.dQ=fmax(a.dQ,r.maxMass_m3s);
   if(k==0)a.left=q[5];
   if(k==60*sub)a.right=q[5];
  }
  double removed=0.;
  if(!energy(e,q,n,loop::rCp,air,dt,removed))return {};
  in+=dt*(n[2].watts+n[3].watts);out+=dt*removed;
  double storage=0.;
  for(auto &v:n)storage+=v.waterC*(v.waterK-air)+v.solidC*(v.solidK-air);
  double rel=fabs(in-out-storage)/in;
  a.dE=fmax(a.dE,rel);
  a.maxT=fmax(a.maxT,fmax(n[2].solidK,n[3].solidK));
  if(series&&(k+1)%sub==0)series[step]={(k+1)*dt,q[1]*6e4,q[3]*6e4,q[5]*6e4,q[0]*6e4,n[2].solidK-273.15,n[3].solidK-273.15,n[0].waterK-273.15,rel};
 }
 a.total=in;return a;
}
#ifdef __CUDACC__
__global__ void batch(Result *g,Row *r){
 int i=blockIdx.x*blockDim.x+threadIdx.x;
 if(i<cases)g[i]=transient(i,10,r+i*ticks);
}
#endif
int main(){
 units();
 std::vector<Result> res(cases);
 std::vector<Row> rows(cases*ticks);
#ifdef __CUDACC__
 Result *g;Row *r;
 CK(cudaMalloc(&g,cases*sizeof(Result)));CK(cudaMalloc(&r,cases*ticks*sizeof(Row)));
 batch<<<4,32>>>(g,r);CK(cudaGetLastError());
 CK(cudaMemcpy(res.data(),g,cases*sizeof(Result),cudaMemcpyDeviceToHost));
 CK(cudaMemcpy(rows.data(),r,cases*ticks*sizeof(Row),cudaMemcpyDeviceToHost));
 CK(cudaFree(g));CK(cudaFree(r));
#else
 for(int i=0;i<cases;i++)res[i]=transient(i,10,rows.data()+i*ticks);
#endif
 double e=0,m=0,h=0,temp=0,flow=0,dtError=0;
 Row ref[ticks],fine[ticks];
 for(int i=0;i<cases;i++){
  auto a=res[i];check(a.total==74400.&&a.left>0&&a.right<0&&fabs(a.left+a.right)<1.e-14);
  e=fmax(e,a.dE);m=fmax(m,a.dQ);h=fmax(h,a.dP);
  auto c=transient(i,10,ref),f=transient(i,20,fine);
  check(c.total==a.total&&f.total==a.total);
  for(int j=0;j<ticks;j++){
   Row v=rows[i*ticks+j],u=ref[j];
   check(v.plateA>0&&v.plateB>0&&v.source>0&&v.balance<1.e-8);
   temp=fmax(temp,fmax(fabs(v.plateA-u.plateA),fmax(fabs(v.plateB-u.plateB),fabs(v.returnT-u.returnT))));
   flow=fmax(flow,fmax(fabs(v.bypass-u.bypass),fmax(fabs(v.l-u.l),fabs(v.r-u.r))));
   dtError=fmax(dtError,fmax(fabs(v.plateA-fine[j].plateA),fabs(v.plateB-fine[j].plateB)));
  }
 }
 printf("128 cases | max abs mass %.4g m3/s pressure %.4g Pa energy rel %.4g\n",m,h,e);
 printf("host comparison %.5g K %.5g L/min | half dt plate difference %.6g K\n",temp,flow,dtError);
 check(temp<1.e-6&&flow<1.e-7&&e<1.e-8&&m<1.e-14&&h<1.e-5);
 FILE *fp=fopen("network_trace.csv","w");check(fp);
 fprintf(fp,"time,A_Lmin,B_Lmin,cross_Lmin,supply_Lmin,plateA_C,plateB_C,return_C,relative\n");
 for(int j=0;j<ticks;j++){
  auto v=rows[99*ticks+j];
  fprintf(fp,"%.1f,%.8f,%.8f,%.8f,%.8f,%.6f,%.6f,%.6f,%.5g\n",v.t,v.l,v.r,v.bypass,v.source,v.plateA,v.plateB,v.returnT,v.balance);
 }
 check(fclose(fp)==0);
 printf("VERIFIED\n");
}
