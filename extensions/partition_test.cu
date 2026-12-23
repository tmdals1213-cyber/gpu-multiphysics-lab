#include "partition.cuh"
#include <string>
using namespace split1;
static double worst=0.,drift=0.,gpu_error=0.;
static void trial(int n,int k,double f,bool two){
    CHECK_LAB(valid(n,k,f));
    std::vector<double> x(n+2),y(n+2),d(n);
    double sum=0;
    for(int i=0;i<n;i++){x[i+1]=(i==k-1?20.:0.)+sin(.08*i)+5.;sum+=x[i+1];}
    Segment l(x.data()+1,k),r(x.data()+1+k,n-k);
#ifdef __CUDACC__
    Device u(x.data()+1,k,0),v(x.data()+1+k,n-k,two?1:0);
#else
    CHECK_LAB(!two);
#endif
    for(int j=0;j<100;j++){
        x[0]=x[1];x[n+1]=x[n];
        for(int i=1;i<=n;i++)y[i]=diffuse(x.data(),i,f);
        x.swap(y);
        double hl=l.a[k],hr=r.a[1];
        l.run(l.a[1],hr,f);r.run(hl,r.a[n-k],f);
#ifdef __CUDACC__
        double left=u.at(k-1),right=v.at(0);
        u.run(u.at(0),right,f);v.run(left,v.at(n-k-1),f);
        u.read(d.data(),0,k);v.read(d.data()+k,0,n-k);
#endif
        double total=0;
        for(int i=0;i<n;i++){
            double b=i<k?l.a[i+1]:r.a[i-k+1];
            worst=fmax(worst,fabs(x[i+1]-b));
#ifdef __CUDACC__
            CHECK_LAB(std::isfinite(d[i]));gpu_error=fmax(gpu_error,fabs(x[i+1]-d[i]));
            total+=d[i];
#else
            total+=b;
#endif
        }
        drift=fmax(drift,fabs(total-sum)/sum);
    }
}
int main(int argc,char**argv){
    bool two=argc==2&&std::string(argv[1])=="--two";
    CHECK_LAB(argc==1||two);
#ifdef __CUDACC__
    if(two){int count=0;CHECK_LAB(cudaGetDeviceCount(&count)==cudaSuccess&&count==2);}
#endif
    CHECK_LAB(!valid(30,1,.2)&&!valid(64,35,.51));
    for(int n:{64,129})for(int k:{2,n/2,n-3})for(double r:{.1,.45})trial(n,k,r,two);
    CHECK_LAB(worst<1.e-11&&drift<1.e-12&&gpu_error<1.e-10);
    std::printf("METRICS abs_K=%.6g balance=%.5g devices=%d\n",worst,drift,
#ifdef __CUDACC__
        two?2:1);
    std::printf("CUDA comparison max_normalized=%.8g\n",gpu_error);
#else
        0);
#endif
    std::printf("VERIFIED partition cases=12\n");
}
