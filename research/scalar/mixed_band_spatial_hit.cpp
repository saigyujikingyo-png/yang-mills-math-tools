// Analytic averaging of the two inner spatial shells at a fixed central band.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
// The standalone program's original entry point is unused in this namespace.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
namespace original {
#include "mixed_band_checkerboard.cpp"
}
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

namespace spatialhit {
using namespace original;
using namespace original::checker;
using Out=std::array<double,20>;
constexpr const char* names="F2 norm2 mean_cond_var spread mean_projected2 sym2 sym_mean time_spatial_diff2 zt_zs Zt2 Zs2 time_gain var_0 var_1 var_2 var_3 var_4 var_5 norm2_transverse_sum norm2_K2_sum";
int group(int r,int mu) {
    std::array<int,3> coord{r%L,r/L%L,r/(L*L)};
    return 2*(mu-1)+(coord[mu%3]+coord[(mu+1)%3])%2;
}
struct Hit {
    int e,which;
    Cell cell;Term t;
};
struct Readout {
    Out out{};
    std::array<double,6> new_mean{};
};
class Geometry {
    std::vector<slice::Paths> paths;
    std::vector<std::array<int,4>> next;
    checker::Observer center_obs;
    Q staple(const Fields& f,int e) const {
        Q h{};
        for(auto& s:paths[e/2].rest)checker::plus(h,mul(mul(f[s[0]],f[s[1]]),f[s[2]]));
        return h;
    }
public:
    explicit Geometry(int seam):paths(4*V*N),next(V*N),center_obs(seam) {
        for(int a=0;a<V*N;++a) {
            next[a][0]=a/V+1<N?a+V:spatial(spatial(a%V,1,2*(seam>=1)),2,2*(seam==2));
            for(int mu=1;mu<4;++mu)next[a][mu]=spatial(a,mu,1);
        }
        for(int a=0;a<V*N;++a)for(int mu=0;mu<4;++mu)for(int nu=mu+1;nu<4;++nu) {
            std::array<int,4> face{edge(a,mu),edge(next[a][mu],nu),edge(next[a][nu],mu)^1,edge(a,nu)^1};
            if(mu){
                if(group(a%V,mu)==group(next[a][nu]%V,mu)||group(a%V,nu)==group(next[a][mu]%V,nu))
                    throw std::logic_error("adjacent parallel spatial links have the same color");
            }
            for(int j=0;j<4;++j) {
                auto& p=paths[face[j]/2];
                int x=face[(j+1)%4],y=face[(j+2)%4],z=face[(j+3)%4];
                if(p.count>=6)throw std::logic_error("too many Wilson staples");
                p.rest[p.count++]=face[j]%2?std::array<int,3>{x,y,z}:std::array<int,3>{z^1,y^1,x^1};
            }
        }
        for(const auto& p:paths)if(p.count!=6)throw std::logic_error("missing staple");
    }
    int labels() const {return center_obs.labels();}
    Readout read(const Fields& f,const Fields& ape,int origin,int label,std::vector<Hit>* save=nullptr) const {
        auto base=center_obs.observe(f,ape,origin,label);
        std::array<double,6> var{},delta{};
        double norm2=0.,transverse_sum=0.,K2_sum=0.;
        for(const auto& v:base.v)norm2+=band::inner(v,v);
        for(int side=0;side<2;++side)for(int r=0;r<V;++r)for(int mu=1;mu<=3;++mu) {
            int x=base.levels[side]*V+r,y=next[x][mu],top=next[x][0];
            const auto& left=f[edge(x,0)];const auto& right=f[edge(y,0)];
            const int central=side?x:top,other=side?top:x,e=edge(other,mu);
            const Vec& v=base.v[3*(central%V)+mu-1];
            Q d=tang(v,f[edge(central,mu)]);
            Cell c;c.staple=staple(f,e);
            c.linear=side?mul(mul(inverse(left),d),right):mul(mul(left,d),inverse(right));
            for(auto& z:c.linear)z*=-beta;
            if(std::abs(dot(c.linear,c.linear)-beta*beta*band::inner(v,v))>2e-12)
                throw std::logic_error("wrong electric coefficient length");
            Term t=moments(c,f[e]);int j=group(other%V,mu);
            Q s0=side?mul(mul(inverse(left),f[edge(central,mu)]),right)
                     :mul(mul(left,f[edge(central,mu)]),inverse(right));
            double v2=band::inner(v,v),K=dot(s0,c.staple)/6.;
            if(std::abs(dot(s0,c.linear))>2e-12)throw std::logic_error("electric staple not perpendicular to force");
            transverse_sum+=v2-std::pow(dot(c.linear,t.axis)/beta,2);
            K2_sum+=v2*K*K;
            var[j]+=t.variance;delta[j]+=t.mean-t.old;
            if(save)save->push_back({e,j,c,t});
        }
        Readout out;double avgvar=0.,avg=0.,d2=0.;
        for(int j=0;j<6;++j){out.new_mean[j]=base.bare+delta[j];avg+=out.new_mean[j]/6.;avgvar+=var[j]/6.;}
        double spread=0.;
        for(double w:out.new_mean){spread+=(w-avg)*(w-avg)/6.;d2+=w*w/6.;}
        double old=base.bare,time=base.row[10],zt=old-time,zs=old-avg;
        out.out={old*old,norm2,avgvar,spread,d2,avg*avg,avg,(time-avg)*(time-avg),zt*zs,zt*zt,zs*zs,
                 .5*(base.row[2]+base.row[3])+base.row[4],var[0],var[1],var[2],var[3],var[4],var[5],transverse_sum,K2_sum};
        return out;
    }
    void check(int seam,Random& rng) const {
        slice::Box box(L,N,2,seam);smeared::SpatialAPE sm(L,N);
        auto f=box.initial(rng,true),ape=sm.apply(f,4);
        auto eq=[](double a,double b,double tol){
            if(std::abs(a-b)>tol)throw std::runtime_error("spatial hit self-test");
        };
        int origin=seam==2?2:3,lab=labels()/3;
        std::vector<Hit> hit;auto val=read(f,ape,origin,lab,&hit);
        auto center=center_obs.observe(f,ape,origin,lab);
        for(int j=0;j<6;++j) {
            Fields g=f;
            int count=0;double df=0.,dS=0.,var=0.;
            for(const auto& h:hit)if(h.which==j) {
                ++count;Q fresh=rng.haar();
                df+=dot(h.cell.linear,fresh)-h.t.old;
                dS+=dot(h.cell.staple,fresh)-dot(h.cell.staple,f[h.e]);
                slice::put(g,h.e,fresh);var+=h.t.variance;
            }
            if(count!=V)throw std::logic_error("invalid two-layer class size");
            eq(read(g,ape,origin,lab).out[5],std::pow(read(g,ape,origin,lab).out[6],2),2e-13);
            eq(center.bare+df,center_obs.observe(g,ape,origin,lab).bare,2e-12);
            eq(box.action(g)-box.action(f),dS,3e-10);
            eq(read(g,ape,origin,lab).new_mean[j],val.new_mean[j],2e-12);
            if(j!=seam)continue;
            double second=0.,fourth=0.,first=0.;int draws=4096;
            for(int k=0;k<draws;++k){
                double sum=0.;for(const auto& h:hit)if(h.which==j)
                    sum+=dot(h.cell.linear,mul(h.t.axis,rng.central(h.t.k)))-h.t.mean;
                first+=sum;second+=sum*sum;fourth+=std::pow(sum,4);
            }
            eq(first/draws,0.,6*std::sqrt(var/draws));
            eq(second/draws,var,6*std::sqrt((fourth/draws-std::pow(second/draws,2))/draws));
        }
        // Differentiate a shell link by a five-point stencil on the real central force.
        const Hit& h=hit[17];
        auto displaced=[&](double step) {
            Fields g=f;
            slice::put(g,h.e,mul({std::cos(step),std::sin(step),0.,0.},f[h.e]));
            return center_obs.observe(g,ape,origin,lab).bare;
        };
        double e=.0004;
        eq((displaced(-2*e)-8*displaced(-e)+8*displaced(e)-displaced(2*e))/(12*e),
           dot(h.cell.linear,mul({0.,1.,0.,0.},f[h.e])),1e-9);
        Fields g=f;std::vector<Q> gauge(V*N);for(auto& q:gauge)q=rng.haar();
        for(int x=0;x<V*N;++x)for(int mu=0;mu<4;++mu)
            slice::put(g,edge(x,mu),mul(gauge[x],mul(f[edge(x,mu)],inverse(gauge[next[x][mu]]))));
        auto gs=read(g,sm.apply(g,4),origin,lab).out;
        for(size_t i=0;i<gs.size();++i)eq(gs[i],val.out[i],2e-12);
        for(int x=0;x<V*N;++x)for(int mu=0;mu<4;++mu)slice::put(g,edge(x,mu),f[edge(next[x][0],mu)]);
        auto moved=read(g,sm.apply(g,4),mod(origin-1,N),lab).out;
        for(size_t i=0;i<moved.size();++i)eq(moved[i],val.out[i],2e-12);
        // Center-valued reference defects are fixed by APE. The 8,2,2,0
        // overlaps give a nonzero component for every compatible corner chart.
        std::vector<bool> witnessed(labels());
        for(int dx:{-2,0,2})for(int dy:{-2,0,2}) {
            Fields model(8*V*N,identity);
            slice::put(model,edge(3*V,3),{0.,1.,0.,0.});
            int r=spatial(spatial(0,1,dx),2,dy);
            slice::put(model,edge(r,3),{-1.,0.,0.,0.});
            Fields model_ape=sm.apply(model,4);
            for(int site=0;site<V;++site)for(int mu=1;mu<4;++mu)
                eq(dot(model_ape[edge(site,mu)],model[edge(site,mu)]),1.,2e-14);
            for(int j=0;j<labels();++j)if(!witnessed[j]) {
                double component=center_obs.observe(model,model_ape,0,j).v[2][0];
                witnessed[j]=std::abs(std::abs(component)-8./(3*V))<1e-12;
            }
        }
        if(std::find(witnessed.begin(),witnessed.end(),false)!=witnessed.end())
            throw std::runtime_error("missing nonzero fixed-box witness");
    }
};
}

int main(int argc,char** argv) {
    using namespace spatialhit;
    if(argc==2&&std::string(argv[1])=="--check"){
        Random rng(7529110473ULL);
        for(int j=0;j<3;++j)Geometry(j).check(j,rng);
        std::cout<<"Three seams, six affine force and action updates, single-link derivative, gauge, shifted time origin, resampling and all nonzero analytic-gradient charts passed.\n";return 0;
    }
    if(argc!=7)throw std::invalid_argument("seam warm count stride block seed");
    int seam=std::stoi(argv[1]),warm=std::stoi(argv[2]),sweeps=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),block=std::stoi(argv[5]);auto seed=std::stoull(argv[6]);
    if(warm<0||sweeps<1||stride<1||block<1||sweeps%(stride*block))return 2;
    slice::Box box(L,N,2,seam);smeared::SpatialAPE ape(L,N);Geometry obs(seam);
    std::mt19937_64 labels(seed^0xee19a2b315cd67e3ULL);
    std::uniform_int_distribution<int> origin(0,5),corner(0,obs.labels()-1);
    Random rng(seed);auto f=box.initial(rng,seed%2);Out sum{};
    std::cout<<std::setprecision(14)<<"# L 6 N 6 beta 2.510363 seam "<<seam<<" warm "<<warm<<" count "<<sweeps
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<'\n'<<"# sweep "<<names<<'\n';
    for(int i=1;i<=warm+sweeps;++i){
        box.sweep(f,beta,rng);int t=i-warm;if(t<=0||t%stride)continue;
        int o=origin(labels),j=corner(labels);
        auto row=obs.read(f,ape.apply(f,4),o,j).out;
        for(size_t k=0;k<row.size();++k)sum[k]+=row[k];
        if(t%(stride*block))continue;
        std::cout<<t;for(auto& z:sum){std::cout<<' '<<z/block;z=0.;}std::cout<<'\n';
    }
    return 0;
}
