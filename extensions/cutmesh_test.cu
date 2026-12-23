#include "cutmesh.cuh"
using namespace cut;
struct Geometry{
    static constexpr int width=6;
    LAB_FN static bool run(int id,double *o){
        double t=.125+.05*(id%16);
        Plane f=id<16?Plane{1.,1.,t}:id<32?Plane{1.,0.,t}:Plane{-.5,1.,.5*t};
        Measure a,b;int m,n;
        if(!refine(f,0,a,m)||!refine(f,5,b,n)||n<4||n>=1024)return false;
        double exact=id<16?.5*t*t:id<32?t:.5*t+.25;
        double length=id<16?sqrt(2.)*t:id<32?1.:sqrt(1.25);
        double ae=fabs(b.area-exact),fe=fabs(b.div-3.*b.area),le=fabs(b.wall-length);
        double me=fabs(a.mx-b.mx)+fabs(a.my-b.my);
        if(!(ae<1e-11&&fe<1e-11&&le<1e-11&&me<1e-11&&b.closure<1e-12))return false;
        o[0]=ae;o[1]=fe;o[2]=le;o[3]=me;o[4]=n;return true;
    }
};
int main(){
    Measure a;int count;
    CHECK_LAB(!refine({0.,0.,0.},1,a,count));
    CHECK_LAB(refine({1.,0.,-.5},2,a,count)&&a.area==0.);
    CHECK_LAB(refine({1.,0.,1.5},2,a,count)&&a.area==1.);
    auto r=lab::batch<Geometry>(48);double z[5]={};
    for(int i=0;i<48;i++)for(int j=0;j<5;j++)z[j]=fmax(z[j],r[i*Geometry::width+1+j]);
    std::printf("METRICS area=%.6g flux=%.6g length=%.6g moment=%.6g max_leaves=%.0f\n",z[0],z[1],z[2],z[3],z[4]);
    std::printf("VERIFIED cutmesh cases=48\n");
}
