#pragma once
#include <cmath>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cstddef>
#ifdef __CUDACC__
#define TH_HD __host__ __device__
#else
#define TH_HD
#endif

namespace thermal {
// SI units. Radiation and network use absolute kelvin. The two scalar linear
// helpers below also work in degrees C if the same convention is used throughout.
TH_HD inline double series(double area,double half_a,double k_a,double r,double half_b,double k_b){
    return area/(half_a/k_a+r+half_b/k_b);
}
TH_HD inline double upwind(double cap,double prev,double dt,double mcp,double up,double ua,double wall){
    return (cap*prev+dt*(mcp*up+ua*wall))/(cap+dt*(mcp+ua));
}
struct Medium { double h,em; }; // linear conductance / area and effective gray emissivity
inline Medium parallel_gap(double h,double ea,double eb){
    if(!(h>=0 && ea>=0 && ea<=1 && eb>=0 && eb<=1))throw std::invalid_argument("gap");
    return {h,(ea*eb>0)?(ea*eb)/(ea+eb-ea*eb):0.};
}
struct Face { int a,b; double area; Medium medium; };
struct Cell {
    double cap;          // J/K
    double source;       // W
    double mcp;          // W/K, constant through one series channel
    double inlet;        // K, only with mcp>0 and upstream<0
    int upstream;        // cell id, -1 for a prescribed inlet
};
struct Law { double conductance, watts; };  // W/K, W from a to b
TH_HD inline Law exchange(const Face& f,double ta,double tb){
    // Exact factorization of Ta^4 - Tb^4, including Ta == Tb.
    const double g=f.area*(f.medium.h+5.670374419e-8*f.medium.em*(ta+tb)*(ta*ta+tb*tb));
    return {g,g*(ta-tb)};
}
// refs use signed one-based face ids. Each face carries one common heat rate.
struct View { const Cell* cells;const Face* faces;const int *offset,*ref; };
TH_HD inline double rhs(int i,View v,const double *t,const Law *flux,double &diag){
    Cell c=v.cells[i];
    double w=c.source;
    if(c.mcp>0)w+=c.mcp*((c.upstream<0?c.inlet:t[c.upstream])-t[i]);
    diag=c.mcp;
    for(int p=v.offset[i];p<v.offset[i+1];p++){
        int k=v.ref[p];Law e=flux[(k>0?k:-k)-1];
        w+=k>0?-e.watts:e.watts;
        diag+=e.conductance;
    }
    return w;
}
TH_HD inline double update(int i,View v,const double* old,const double* t,const Law* flux,double dt){
    double diag;
    const double w=rhs(i,v,t,flux,diag);
    const double cd=v.cells[i].cap/dt;
    return t[i]+(cd*(old[i]-t[i])+w)/(cd+diag);
}
#ifdef __CUDACC__
static __global__ void flux_kernel(int nf,View v,const double* t,Law *f){
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j<nf){Face a=v.faces[j];f[j]=exchange(a,t[a.a],t[a.b]);}
}
static __global__ void step_kernel(int n,View v,const double* old,const double* t,const Law* f,double dt,double* out){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n)out[i]=update(i,v,old,t,f,dt);
}
#endif
struct Grid {int first,nx,ny;};
struct Network {
    std::vector<Cell> cells;
    std::vector<Face> faces;
    std::vector<int> offset,ref;
    Grid add(int nx,int ny,Cell c){
        if(nx<=0||ny<=0||nx>10000000/ny)throw std::invalid_argument("bad plane");
        Grid r{int(cells.size()),nx,ny};cells.insert(cells.end(),nx*ny,c);return r;
    }
    // Coincident, axis-aligned uniform planes. Exact overlap by integer breakpoints.
    void couple(Grid a,Grid b,double width,double height,Medium medium){
        if(!(width>0&&height>0))throw std::invalid_argument("plane extents");
        for(int y=0;y<a.ny;y++)for(int x=0;x<a.nx;x++){
            long long x0=1LL*x*b.nx,x1=x0+b.nx,y0=1LL*y*b.ny,y1=y0+b.ny;
            for(int j=int(y0/a.ny);1LL*j*a.ny<y1;++j)for(int i=int(x0/a.nx);1LL*i*a.nx<x1;++i){
                auto dx=std::min(x1,1LL*(i+1)*a.nx)-std::max(x0,1LL*i*a.nx);
                auto dy=std::min(y1,1LL*(j+1)*a.ny)-std::max(y0,1LL*j*a.ny);
                double area=(width*dx/a.nx/b.nx)*(height*dy/a.ny/b.ny);
                faces.push_back({a.first+x+y*a.nx,b.first+i+j*b.nx,area,medium});
            }
        }
    }
    void build(){
        int n=int(cells.size());if(!n)throw std::invalid_argument("empty network");
        std::vector<int> used(n);
        for(int i=0;i<n;i++){
            auto c=cells[i];
            if(!(c.cap>0&&c.mcp>=0&&std::isfinite(c.cap+c.source+c.mcp)&&
                c.upstream>=-1&&c.upstream<n&&c.upstream!=i))throw std::invalid_argument("cell");
            if(c.upstream>=0){
                if(c.mcp<=0||cells[c.upstream].mcp!=c.mcp||++used[c.upstream]>1)
                    throw std::invalid_argument("unbalanced flow chain");
            }else if(c.mcp>0&&!(c.inlet>0&&std::isfinite(c.inlet)))throw std::invalid_argument("inlet K");
        }
        offset.assign(n+1,0);ref.resize(2*faces.size());
        for(const auto& f:faces){
            if(!(f.a>=0&&f.b>=0&&f.a<n&&f.b<n&&f.a!=f.b&&f.area>0&&f.medium.h>=0&&
               f.medium.em>=0&&f.medium.em<=1&&std::isfinite(f.area+f.medium.h)))throw std::invalid_argument("face");
            offset[f.a+1]++;offset[f.b+1]++;
        }
        for(int i=0;i<n;i++)offset[i+1]+=offset[i];
        auto ptr=offset;
        for(int j=0;j<int(faces.size());j++){
            ref[ptr[faces[j].a]++]=j+1;ref[ptr[faces[j].b]++]=-j-1;
        }
    }
    View view()const{return {cells.data(),faces.data(),offset.data(),ref.data()};}
};
struct Audit{int iterations;double residual_W,imbalance_J;};
inline Audit step(const Network& g,std::vector<double>& t,double dt,double tol_W=1.e-8,int max_iter=400){
    // Nonlinear backward Euler. Never commit an unconverged or nonphysical step.
    if(!(dt>0&&std::isfinite(dt)&&tol_W>0&&g.offset.size()==t.size()+1&&t.size()==g.cells.size()
        &&g.ref.size()==g.faces.size()*2))throw std::invalid_argument("build or dt");
    auto v=g.view();auto trial=t;auto next=t;
    std::vector<Law> flux(g.faces.size());
    for(int k=0;k<=max_iter;k++){
        for(double x:trial)if(!(x>0&&std::isfinite(x)))throw std::domain_error("temperature K");
        for(size_t j=0;j<g.faces.size();j++){auto f=g.faces[j];flux[j]=exchange(f,trial[f.a],trial[f.b]);}
        double maxr=0,net=0;
        for(int i=0;i<int(t.size());i++){
            double diag;auto c=g.cells[i];
            double r=c.cap*(trial[i]-t[i])/dt-rhs(i,v,trial.data(),flux.data(),diag);
            if(!std::isfinite(r))throw std::domain_error("residual");
            maxr=std::max(maxr,std::abs(r));
            double adv=c.mcp*((c.upstream<0?c.inlet:trial[c.upstream])-trial[i]);
            net+=c.cap*(trial[i]-t[i])-dt*(c.source+adv);
            next[i]=update(i,v,t.data(),trial.data(),flux.data(),dt);
        }
        if(maxr<tol_W){t.swap(trial);return {k,maxr,net};}
        trial.swap(next);
    }
    throw std::runtime_error("nonlinear heat step did not converge");
}
}
#undef TH_HD
