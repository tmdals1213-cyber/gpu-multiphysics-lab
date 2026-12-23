#include "settling.cuh"
using namespace settling;
struct Drop {
    static constexpr int width=6;
    LAB_FN static bool run(int id,double *o){
        Gas a{1.2,1.8e-5,id%2?.04:-.04};
        Grain g{1000.+500.*(id/16),1.e-6*(5.+(id/2%8)*2.)};
        double r=tau(a,g),w=terminal(a,g),h=.001;
        Track b{0.,h,0.,0.,0.,false};
        if(!advance(a,g,b,r)||b.deposited)return false;
        double error=fabs(b.vz/w-(1.-exp(-1.)))+fabs(b.vx/a.u-(1.-exp(-1.)));
        if(error>1e-10)return false;
        Track once{0.,h,0.,0.,0.,false},many=once;
        double duration=h/(-w)+2.*r;
        if(!advance(a,g,once,duration)||!once.deposited)return false;
        for(int j=0;j<100;j++)if(!advance(a,g,many,duration/100.))return false;
        double drift=fabs(many.t-once.t)/duration+fabs(many.x-once.x)/h;
        if(!many.deposited||many.z!=0.||drift>1.e-10||fabs(once.x-a.u*h/(-w))>1.e-10)return false;
        double t=once.t;
        if(!advance(a,g,once,r)||once.t!=t)return false;
        Track free{0.,h,0.,0.,0.,false};
        if(!advance(a,g,free,.5))return false;
        o[0]=free.deposited?1.:0.;o[1]=w;o[2]=t;o[3]=drift;o[4]=once.x;return true;
    }
};
int main(){
    Track t{0.,1.,0.,0.,0.,false};
    CHECK_LAB(!advance({1.2,1.8e-5,20.},{1000.,.001},t,.1)&&t.t==0.);
    CHECK_LAB(!advance({1.2,0.,0.},{1000.,1.e-5},t,.1));
    auto a=lab::batch<Drop>(64);int hits=0;double drift=0;
    for(int j=0;j<64;j++){
        auto p=a.data()+1+j*Drop::width;
        if(j%2)CHECK_LAB(p[0]==p[-Drop::width]&&fabs(p[4]+p[4-Drop::width])<1e-10);
        int predicted=.5>=p[2];
        CHECK_LAB(p[0]==predicted);hits+=predicted;drift=fmax(drift,p[3]);
    }
    CHECK_LAB(hits>0&&hits<64);
    std::printf("METRICS hits=%d suspended=%d split_error=%.5g\n",hits,64-hits,drift);
    std::printf("VERIFIED settling cases=64\n");
}
