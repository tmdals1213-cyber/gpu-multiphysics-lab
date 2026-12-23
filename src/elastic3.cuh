#pragma once
#include "controlled_bridge.cuh"
// Small-strain isotropic elasticity on 6 linear tetrahedra per Cartesian brick.
// Matrix-free stiffness and its diagonal share exactly the same geometry.
namespace solid5 {
constexpr int X=5,Y=4,Z=3,N=X*Y*Z,F=N*3;
constexpr double dx=.01,dy=.008,dz=.004,vol=dx*dy*dz/6.;
struct Model {double E,nu,alpha,reference;int restraint;};
struct Node {double x,y,z,T,ux,uy,uz,meanVm;};
struct Stats {double topC,disp,vm,res,analytical,heat,average,steps;};
FN inline bool fixed(int n,int i,int bc){
 if(bc==1)return n%X==0; // one clamped end
 if(bc==2)return i==0?(n%X==0||n%X==X-1):i==1?n/X%Y==0:n/(X*Y)==0;
 // 3-2-1 removal of rigid motion, compatible with uniform free expansion.
 return n==0||(n==X-1&&i>0)||(n==X*(Y-1)&&i==2);
}
FN inline double dot(const double *p,const double *q){
 double v=0.;for(int j=0;j<F;j++)v+=p[j]*q[j];return v;
}
// Apply internal nodal forces. Thermal strain is omitted for search directions.
FN inline double forces(Model b,const double *T,const double *u,double *out,double *diag,
                        double *sums,int *counts){
 const double mu=b.E/(2*(1+b.nu)),la=2*mu*b.nu/(1-2*b.nu);
 for(int i=0;i<F;i++){out[i]=0.;if(diag)diag[i]=0.;}
 const int stride[3]={1,X,X*Y};const double h[3]={dx,dy,dz};double peak=0.;
 for(int k=0;k<Z-1;k++)for(int j=0;j<Y-1;j++)for(int i=0;i<X-1;i++)
 for(int a=0;a<3;a++)for(int next=1;next<=2;next++){
  int q=(a+next)%3,d=3-a-q;
  int n[4];n[0]=i+X*(j+Y*k);n[1]=n[0]+stride[a];n[2]=n[1]+stride[q];n[3]=n[2]+stride[d];
  double grad[4][3]={},g[3][3]={};
  grad[0][a]=-1./h[a];grad[1][a]=1./h[a];
  grad[1][q]=-1./h[q];grad[2][q]=1./h[q];
  grad[2][d]=-1./h[d];grad[3][d]=1./h[d];
  double eth=0.;
  for(int t=0;t<4;t++){
   if(T)eth+=.25*b.alpha*(T[n[t]]-b.reference);
   for(int l=0;l<3;l++)for(int m=0;m<3;m++)g[l][m]+=u[3*n[t]+l]*grad[t][m];
  }
  double s[3][3],tr=g[0][0]+g[1][1]+g[2][2]-3*eth;
  for(int l=0;l<3;l++)for(int m=0;m<3;m++)
   s[l][m]=mu*(g[l][m]+g[m][l])+(l==m?la*tr-2.*mu*eth:0.);
  if(sums){
   double dev=0.,avg=(s[0][0]+s[1][1]+s[2][2])/3.;
   for(int l=0;l<3;l++)for(int m=0;m<3;m++){
    double w=s[l][m]-(l==m?avg:0.);dev+=w*w;
   }
   double vm=sqrt(1.5*dev);
   peak=fmax(peak,vm);
   for(int t=0;t<4;t++){sums[n[t]]+=vm;counts[n[t]]++;}
  }
  for(int t=0;t<4;t++)for(int l=0;l<3;l++){
   int I=3*n[t]+l;
   for(int m=0;m<3;m++){
    double r=grad[t][m];out[I]+=vol*s[l][m]*r;
    if(diag)diag[I]+=vol*r*r*(mu+(l==m?la+mu:0.));
   }
  }
 }
 return peak;
}
FN inline Stats displacement(Model b,const double *T,Node *data){
 double u[F]={},r[F],p[F],z[F],D[F],v[F],vm[N]={};int cnt[N]={};
 Stats ans{};
 if(!(b.E>0.&&b.nu>-.99&&b.nu<.5))return ans;
 forces(b,T,u,v,D,nullptr,nullptr);
 for(int i=0;i<F;i++){r[i]=fixed(i/3,i%3,b.restraint)?0.:-v[i];p[i]=z[i]=r[i]/D[i];}
 double first=dot(r,r),rz=dot(r,z);
 for(int it=0;it<400&&dot(r,r)>first*1.e-20;it++){
  forces(b,nullptr,p,v,nullptr,nullptr,nullptr);
  double pk=dot(p,v);if(!(pk>0.))return {};
  double f=rz/pk;
  for(int i=0;i<F;i++){
   u[i]+=f*p[i];r[i]=fixed(i/3,i%3,b.restraint)?0.:r[i]-f*v[i];z[i]=r[i]/D[i];
  }
  double rn=dot(r,z);
  for(int i=0;i<F;i++)p[i]=z[i]+rn/rz*p[i];
  rz=rn;ans.steps=it+1;
 }
 ans.vm=forces(b,T,u,v,nullptr,vm,cnt)*1.e-6;
 double sum=0.;
 for(int i=0;i<F;i++)if(!fixed(i/3,i%3,b.restraint))sum+=v[i]*v[i];
 ans.res=sqrt(sum/fmax(first,1.e-30));
 for(int n=0;n<N;n++){
  double x=dx*(n%X),y=dy*(n/X%Y),z0=dz*(n/(X*Y));
  double a=u[3*n]*1.e6,c=u[3*n+1]*1.e6,d=u[3*n+2]*1.e6;
  data[n]={x*1000.,y*1000.,z0*1000.,T[n]-273.15,a,c,d,vm[n]*1.e-6/cnt[n]};
  ans.disp=fmax(ans.disp,sqrt(a*a+c*c+d*d));ans.topC=fmax(ans.topC,T[n]-273.15);
  ans.average+=data[n].meanVm/N;
  if(b.restraint!=1){
   double et=b.alpha*(T[n]-b.reference)*1.e6;
   double w=b.restraint==2?et*(1.+b.nu):et;
   ans.analytical=fmax(ans.analytical,fmax(fabs(a-(b.restraint==2?0.:x*et)),fmax(fabs(c-y*w),fabs(d-z0*w))));
  }
 }
 return ans;
}
// Steady temperature on the nodal grid, insulated outer sides except for
// two heated patches on z=max and an isothermal coolant boundary on z=0.
FN inline double temperature(double *T,double A,double B,double coolant){
 const int jump[3]={1,X,X*Y},size[3]={X,Y,Z};
 const double d[3]={dx,dy,dz};
 for(int n=0;n<N;n++)T[n]=coolant;
 double diff=0.;
 for(int step=0;step<500;step++){
  diff=0.;
  for(int n=X*Y;n<N;n++){
   int pos[3]={n%X,n/X%Y,n/(X*Y)};
   bool pad=pos[2]==Z-1&&pos[0]!=2&&(pos[1]==1||pos[1]==2);
   double s=0.,den=0.;
   for(int i=0;i<3;i++){
    double w=1./(d[i]*d[i]);
    if(pos[i]>0){s+=w*T[n-jump[i]];den+=w;}
    if(pos[i]<size[i]-1){s+=w*T[n+jump[i]];den+=w;}
   }
   double next=pad?(pos[0]<2?A:B):s/den;
   diff=fmax(diff,fabs(next-T[n]));T[n]=next;
  }
  if(diff<1.e-10)break;
 }
 return diff;
}
}
