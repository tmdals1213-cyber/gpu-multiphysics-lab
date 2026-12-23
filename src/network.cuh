#pragma once
#include "fluid_loop.cuh"
// Small closed transport networks. Pressure in Pa, volume flow in m3/s, heat in W.
// One invocation per independent network. No dynamic storage or device synchronization.
namespace circuit {
struct Link { int from,to; loop::Resistance loss; double source; bool open; };
struct Balance { bool valid; double maxMass_m3s,maxDrop_Pa; int iterations; };
template<int N> FN bool linear(double (&a)[N][N+1],double (&x)[N]){
 for(int k=0;k<N;k++){
  int p=k;
  for(int i=k+1;i<N;i++)if(fabs(a[i][k])>fabs(a[p][k]))p=i;
  if(!(fabs(a[p][k])>1.e-24))return false;
  if(p!=k)for(int j=k;j<=N;j++){double tmp=a[k][j];a[k][j]=a[p][j];a[p][j]=tmp;}
  for(int i=k+1;i<N;i++){
   double w=a[i][k]/a[k][k];
   for(int j=k;j<=N;j++)a[i][j]-=w*a[k][j];
  }
 }
 for(int k=N-1;k>=0;k--){
  double z=a[k][N];
  for(int j=k+1;j<N;j++)z-=a[k][j]*x[j];
  x[k]=z/a[k][k];
  if(!(fabs(x[k])<1.e100))return false;
 }
 return true;
}
template<int N,int M> FN double build(const Link (&l)[M],const double (&p)[N],double (&q)[M],
                                     double (&a)[N][N+1],double &mismatch){
 for(int i=0;i<N;i++)for(int j=0;j<=N;j++)a[i][j]=0.;
 mismatch=0.;
 for(int e=0;e<M;e++){
  const Link &s=l[e];int i=s.from,j=s.to;
  q[e]=0.;if(!s.open)continue;
  double head=p[i]-p[j]+s.source;
  double flow=loop::evaluate(s.loss,fabs(head))*(head>=0.?1.:-1.);
  if(!(fabs(flow)<1.e10))return 1.e99;
  q[e]=flow;
  double d=1./(s.loss.a+2.*s.loss.b*fabs(flow));
  a[i][i]+=d;a[j][j]+=d;a[i][j]-=d;a[j][i]-=d;
  a[i][N]-=flow;a[j][N]+=flow;
  mismatch=fmax(mismatch,fabs(head-loop::drop(s.loss,flow)));
 }
 double residual=0.;
 for(int i=0;i<N;i++)residual=fmax(residual,fabs(a[i][N]));
 for(int j=0;j<=N;j++)a[0][j]=0.;
 a[0][0]=1.;
 return residual;
}
template<int N,int M> FN Balance solve(const Link (&l)[M],double (&p)[N],double (&q)[M]){
 bool visited[N]={};visited[0]=true;
 for(int e=0;e<M;e++){
  const Link &s=l[e];
  if(s.from<0||s.to<0||s.from>=N||s.to>=N||s.from==s.to||
    !(s.loss.a>0.&&s.loss.a<1.e30&&s.loss.b>=0.&&s.loss.b<1.e30&&fabs(s.source)<1.e12))return {};
 }
 for(int n=0;n<N;n++)for(int e=0;e<M;e++)if(l[e].open){
  int i=l[e].from,j=l[e].to;if(visited[i]||visited[j])visited[i]=visited[j]=true;
 }
 for(int i=0;i<N;i++)if(!visited[i]||!(fabs(p[i])<1.e12))return {};
 p[0]=0.;
 double a[N][N+1],step[N],trial[N],error;
 for(int it=0;it<40;it++){
  double norm=build(l,p,q,a,error);
  if(norm<1.e-14&&error<1.e-5)return {true,norm,error,it};
  if(!(norm<1.e90)||!linear(a,step))return {};
  bool accepted=false;
  for(double u=1.;u>1.e-6;u*=.5){
   for(int i=0;i<N;i++)trial[i]=p[i]+u*step[i];
   if(build(l,trial,q,a,error)<norm){
    for(int i=0;i<N;i++)p[i]=trial[i];
    accepted=true;break;
   }
  }
  if(!accepted)return {};
 }
 return {};
}
// Each junction is a perfectly mixed fluid volume with a lumped solid.
// Eliminate solid temperature analytically in the common implicit update.
struct Node {double waterC,solidC,conductance,ua,watts,waterK,solidK;};
template<int N,int M> FN bool energy(const Link (&l)[M],const double (&q)[M],Node (&node)[N],
                    double rcp,double air,double dt,double &removed){
 if(!(dt>0&&rcp>0&&air>0))return false;
 double a[N][N+1]={},w[N],z[N];removed=0.;
 for(int i=0;i<N;i++){
  Node &b=node[i];double k=b.conductance;
  if(!(b.waterC>0.&&b.solidC>0.&&k>=0.&&b.ua>=0.&&b.waterK>0.&&b.solidK>0.))return false;
  double d=k/(b.solidC/dt+k);
  a[i][i]=b.waterC/dt+b.ua+d*b.solidC/dt;
  a[i][N]=b.waterC/dt*b.waterK+b.ua*air+d*(b.solidC/dt*b.solidK+b.watts);
 }
 for(int e=0;e<M;e++){
  int i=l[e].from,j=l[e].to;
  if(i<0||j<0||i>=N||j>=N||!(fabs(q[e])<1.e10)||(!l[e].open&&q[e]!=0.))return false;
  if(q[e]<0.){int t=i;i=j;j=t;}
  double cc=rcp*fabs(q[e]);
  a[i][i]+=cc;a[j][i]-=cc;
 }
 if(!linear(a,w))return false;
 for(int i=0;i<N;i++){
  Node &b=node[i];
  z[i]=(b.solidC*b.solidK+dt*(b.watts+b.conductance*w[i]))/(b.solidC+dt*b.conductance);
  if(!(z[i]>0.&&w[i]>0.))return false;
  removed+=b.ua*(w[i]-air);
 }
 for(int i=0;i<N;i++){node[i].waterK=w[i];node[i].solidK=z[i];}
 return true;
}
}
