#include "multigrid.cuh"
using namespace mg;
using Vec=std::vector<double>;
constexpr double pi=3.141592653589793;
static Vec solve(int n,const Vec& rhs,bool gpu){
    CHECK_LAB(size_ok(n));
    std::vector<Patch> p;
    for(int s=n;s>=2;s/=2){
        int m=(s+1)*(s+1);double *u=nullptr,*r=nullptr;
#ifdef __CUDACC__
        if(gpu){
            CHECK_LAB(cudaMalloc(&u,m*sizeof(double))==cudaSuccess);
            CHECK_LAB(cudaMalloc(&r,m*sizeof(double))==cudaSuccess);
            CHECK_LAB(cudaMemset(r,0,m*sizeof(double))==cudaSuccess);
            if(s==n)CHECK_LAB(cudaMemcpy(r,rhs.data(),m*sizeof(double),cudaMemcpyHostToDevice)==cudaSuccess);
        }else
#endif
        {
            u=new double[m]();r=new double[m]();
            if(s==n)for(int i=0;i<m;i++)r[i]=rhs[i];
        }
        p.push_back({s,u,r});
    }
    apply(clear,p[0],p[0],gpu);
    for(int k=0;k<12;k++)cycle(p.data(),gpu);
    Vec result(rhs.size());
#ifdef __CUDACC__
    if(gpu)CHECK_LAB(cudaMemcpy(result.data(),p[0].u,rhs.size()*sizeof(double),cudaMemcpyDeviceToHost)==cudaSuccess);
    else
#endif
        for(size_t i=0;i<rhs.size();i++)result[i]=p[0].u[i];
    for(auto a:p){
#ifdef __CUDACC__
        if(gpu){CHECK_LAB(cudaFree(a.u)==cudaSuccess&&cudaFree(a.rhs)==cudaSuccess);continue;}
#endif
        delete[] a.u;delete[] a.rhs;
    }
    return result;
}
int main(){
    CHECK_LAB(!size_ok(48)&&!size_ok(0));
    double parity=0.,worst=0.,err[3]={};
    for(int j=0;j<3;j++){
        int n=16<<j,s=n+1;Vec f(s*s),truth(s*s);
        for(int y=1;y<n;y++)for(int x=1;x<n;x++){
            int i=x+s*y;
            truth[i]=sin(pi*x/n)*sin(pi*y/n);
            f[i]=2*pi*pi*truth[i]/(n*n);
        }
        auto h=solve(n,f,false);
#ifdef __CUDACC__
        auto u=solve(n,f,true);
#else
        auto u=h;
#endif
        Patch a{n,u.data(),f.data()};
        for(int y=0;y<=n;y++)for(int x=0;x<=n;x++){
            int i=x+s*y;
            CHECK_LAB(std::isfinite(u[i])&&std::isfinite(h[i]));
            parity=fmax(parity,fabs(u[i]-h[i]));
            err[j]=fmax(err[j],fabs(u[i]-truth[i]));
            if(x&&y&&x<n&&y<n)worst=fmax(worst,fabs(residual(a,i))*n*n/(2*pi*pi));
            else CHECK_LAB(u[i]==0.);
        }
    }
    CHECK_LAB(err[2]<.00021 && err[2]<.26*err[1] && err[1]<.26*err[0]);
    CHECK_LAB(worst<1.e-8 && parity<1.e-8);
    std::printf("METRICS err16=%.7g err32=%.7g err64=%.7g residual=%.7g\n",err[0],err[1],err[2],worst);
#ifdef __CUDACC__
    std::printf("CUDA comparison max_normalized=%.8g\n",parity);
#endif
    std::printf("VERIFIED multigrid cases=3\n");
}
