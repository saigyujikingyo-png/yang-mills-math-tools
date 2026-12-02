// Conditional Wilson bridge sweeps at fixed endpoints, reference and center.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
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

namespace relax {
using namespace original;
using slice::Fields;
using checker::L;using checker::N;using checker::V;using checker::beta;
using checker::edge;using checker::spatial;
constexpr int nlinks=4*N*V;
constexpr std::uint64_t label_mask=0x8598a82df834c713ULL;
constexpr std::uint64_t bridge_mask=0x44a25091be03d937ULL;
constexpr std::uint64_t order_mask=0xca4611df85f730aaULL;
constexpr const char* columns="F0 F0sq F2 F2sq F0F2 G1 F4 F4sq F0F4 G2 F8 F8sq F0F8 G4 F16 F16sq F0F16 G8";
using Result=std::array<double,18>;

class Grid {
    std::vector<slice::Paths> incident;
    std::vector<std::array<int,4>> next;
    std::array<std::vector<int>,N> active;
    void face(std::array<int,4> p){
        for(int j=0;j<4;++j){
            int e=p[j],a=p[(j+1)%4],b=p[(j+2)%4],c=p[(j+3)%4];auto& group=incident[e/2];
            if(group.count==6)throw std::logic_error("repeated Wilson face");
            group.rest[group.count++]=e%2?std::array<int,3>{a,b,c}:std::array<int,3>{c^1,b^1,a^1};
        }
    }
public:
    explicit Grid(int seam):incident(nlinks),next(N*V){
        for(int a=0;a<N*V;++a){
            const int t=a/V,r=a%V;
            next[a][0]=t+1<N?a+V:spatial(spatial(r,1,2*(seam>=1)),2,2*(seam==2));
            for(int mu=1;mu<4;++mu)next[a][mu]=spatial(a,mu,1);
        }
        for(int a=0;a<N*V;++a)for(int mu=0;mu<4;++mu)for(int nu=mu+1;nu<4;++nu)
            face({edge(a,mu),edge(next[a][mu],nu),edge(next[a][nu],mu)^1,edge(a,nu)^1});
        for(const auto& x:incident)if(x.count!=6)throw std::logic_error("missing staple");
        for(int center=0;center<N;++center){
            for(int e=0;e<nlinks;++e){
                int delta=slice::mod(e/(4*V)-center,N);
                bool live=e%4?delta==1||delta==N-1:delta==0||delta==1||delta==N-2||delta==N-1;
                if(live)active[center].push_back(e);
            }
            if(active[center].size()!=(4+2*3)*V)throw std::logic_error("bridge count");
        }
    }
    int top(int a) const{return next[a][0];}
    Q staple(const Fields& f,int e) const {
        Q s{};
        for(const auto& path:incident[e].rest){
            const Q q=mul(mul(f[path[0]],f[path[1]]),f[path[2]]);
            for(int j=0;j<4;++j)s[j]+=q[j];
        }
        return s;
    }
    const std::vector<int>& ordered(int center) const{return active[center];}
    void sweep(Fields& f,int center,bool reverse,Random& rng) const {
        const auto& list=active[center];
        for(size_t j=0;j<list.size();++j){
            int e=list[reverse?list.size()-1-j:j];Q s=staple(f,e);double n=std::sqrt(dot(s,s));
            if(n<1e-14)slice::put(f,2*e,rng.haar());
            else{for(double& z:s)z/=n;slice::put(f,2*e,mul(s,rng.central(beta*n)));}
        }
    }
    // Density of the ordered path given its end configurations. The intermediate
    // array is determined uniquely because every active link is updated once.
    double log_transition(Fields f,const Fields& end,int center,bool reverse) const {
        double total=0.;const auto& list=active[center];
        for(size_t j=0;j<list.size();++j){
            int e=list[reverse?list.size()-1-j:j];Q s=staple(f,e);double k=beta*std::sqrt(dot(s,s));
            double logz=k<1e-14?0.:std::log(2*std::cyl_bessel_i(1.,k)/k);
            total+=beta*dot(s,end[2*e])-logz;slice::put(f,2*e,end[2*e]);
        }
        if(f!=end)throw std::logic_error("frozen links changed");
        return total;
    }
};

// The reference and center never move. Their q, gradient and spatial force
// remain fixed while the two adjacent electric layers are evaluated afresh.
class Score {
    struct Term {int left,right,other;Q tangent;bool upper;};
    double constant;
    std::vector<Term> terms;
public:
    Score(const Grid& grid,const Fields& f,const checker::Partial& a):constant(a.constant){
        terms.reserve(6*V);
        for(int side=0;side<2;++side)for(int r=0;r<V;++r)for(int mu=1;mu<4;++mu){
            int x=a.levels[side]*V+r,up=grid.top(x),c=side==0?up:x;
            terms.push_back({edge(x,0),edge(spatial(x,mu,1),0),edge(side==0?x:up,mu),
                             checker::tang(a.v[3*(c%V)+mu-1],f[edge(c,mu)]),side==0});
        }
    }
    double operator()(const Fields& f) const {
        double dd=0.;
        for(const auto& p:terms){
            const Q& high=p.upper?p.tangent:f[p.other];const Q& low=p.upper?f[p.other]:p.tangent;
            dd+=dot(mul(f[p.left],high),mul(low,f[p.right]));
        }
        return constant-beta*dd;
    }
};

Result observe(const Fields& base,const Grid& grid,const checker::Observer& obs,const smeared::SpatialAPE& ape,
               int origin,int label,Random& rng,std::mt19937_64& order){
    const auto partial=obs.observe(base,ape.apply(base,4),origin,label);
    Score score(grid,base,partial);
    const double f0=partial.bare;
    if(std::abs(f0-score(base))>2e-11)throw std::logic_error("baseline score mismatch");
    Fields internal=base;Result out{};out[0]=f0;out[1]=f0*f0;
    int index=2;
    for(int j=1;j<=16;++j){
        grid.sweep(internal,(origin+3)%N,(order()&1U)!=0,rng);
        if(j!=2&&j!=4&&j!=8&&j!=16)continue;
        double f=score(internal);out[index++]=f;out[index++]=f*f;out[index++]=f0*f;
        out[index++]=.5*(f0-f)*(f0-f);
    }
    return out;
}

void check(){
    Random rng(71980217431),step(71980217433);std::cout<<std::setprecision(12);
    for(int kind=0;kind<3;++kind){
        Grid grid(kind);slice::Box box(L,N,2,kind);checker::Observer obs(kind);smeared::SpatialAPE ape(L,N);
        auto base=box.initial(rng,true);auto sm=ape.apply(base,4);
        band::Observer old(L,N,2,kind);double ave=0.,force_error=0.,balance_error=0.,staple_error=0.;
        for(int e=0;e<nlinks;e+=73){
            auto changed=base;Q replacement=rng.haar();slice::put(changed,2*e,replacement);
            Q s=grid.staple(base,e);
            staple_error=std::max(staple_error,std::abs((box.action(changed)-box.action(base))-(dot(s,replacement)-dot(s,base[2*e]))));
        }
        for(int origin=0;origin<N;++origin){
            int center=(origin+3)%N;std::array<int,N> tlinks{},slinks{};
            for(int e:grid.ordered(center)){if(e%4)++slinks[e/(4*V)];else ++tlinks[e/(4*V)];}
            for(int t=0;t<N;++t){
                // Classify each time interval by the cyclic path from the
                // fixed left endpoint, independently of the center formula.
                int dist=slice::mod(t-(origin+1),N);
                if(tlinks[t]!=(dist<4?V:0)||slinks[t]!=((dist==1||dist==3)?3*V:0))
                    throw std::logic_error("wrong frozen geometry");
            }
            for(int lab=0;lab<obs.labels();++lab){
                auto a=obs.observe(base,sm,origin,lab);Score score(grid,base,a);
                ave+=a.bare*a.bare;force_error=std::max(force_error,std::abs(a.bare-score(base)));
            }
            auto a=obs.observe(base,sm,origin,0);Score score(grid,base,a);
            for(bool reverse:{false,true}){
                auto changed=base;grid.sweep(changed,center,reverse,step);
                double shadow=obs.observe(changed,ape.apply(changed,4),origin,0).bare;
                force_error=std::max(force_error,std::abs(shadow-score(changed)));
                double pf=grid.log_transition(base,changed,center,reverse);
                double pr=grid.log_transition(changed,base,center,!reverse);
                balance_error=std::max(balance_error,std::abs((pf-pr)-beta*(box.action(changed)-box.action(base))));
            }
        }
        force_error=std::max(force_error,std::abs(ave/(N*obs.labels())-old.measure(base,sm,beta)[3]));
        if(staple_error>1e-9||balance_error>2e-8||force_error>2e-10)throw std::logic_error("statistic or conditional law self-check");
        std::cout<<"seam "<<kind<<" active "<<grid.ordered(0).size()<<" score "<<force_error
                 <<" detailed_balance "<<balance_error<<" staple "<<staple_error<<'\n';
    }
}
#ifdef YM_RELAX_ORBIT_REPLAY
int replay(char** argv){
    int kind=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]),block=std::stoi(argv[5]);
    auto seed=std::stoull(argv[6]);if(kind<0||kind>2||warm<0||count<=0||stride<=0||block<=0||count%(stride*block))return 2;
    slice::Box box(L,N,2,kind);checker::Observer actual(kind);band::Observer orbit(L,N,2,kind);smeared::SpatialAPE ape(L,N);
    Random outer(seed);std::mt19937_64 labels(seed^label_mask);
    std::uniform_int_distribution<int> time(0,N-1),label(0,actual.labels()-1);auto f=box.initial(outer,seed%2);
    std::cout<<std::setprecision(14)<<"# L 6 N 6 beta 2.510363 k 2 seam "<<kind<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<"\n# sweep previously_sampled_F0sq orbit_F0sq\n";
    double sampled=0.,all=0.;
    for(int it=1;it<=warm+count;++it){
        box.sweep(f,beta,outer);int t=it-warm;if(t<=0||t%stride)continue;
        int o=time(labels),lab=label(labels);auto sm=ape.apply(f,4);
        double f0=actual.observe(f,sm,o,lab).bare;sampled+=f0*f0;all+=orbit.measure(f,sm,beta)[3];
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<sampled/block<<' '<<all/block<<'\n';sampled=0.;all=0.;
    }
    return 0;
}
#endif
}

int main(int argc,char** argv){
    using namespace relax;
    if(argc==2&&std::string(argv[1])=="--check"){check();return 0;}
#ifdef YM_RELAX_ORBIT_REPLAY
    if(argc==8&&std::string(argv[7])=="--orbit")return replay(argv);
#endif
    if(argc!=7)return 2;
    int kind=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]),block=std::stoi(argv[5]);
    auto seed=std::stoull(argv[6]);if(kind<0||kind>2||warm<0||count<=0||stride<=0||block<=0||count%(stride*block))return 2;
    const Grid grid(kind);slice::Box box(L,N,2,kind);checker::Observer obs(kind);smeared::SpatialAPE ape(L,N);
    Random outer(seed),inner(seed^bridge_mask);std::mt19937_64 labels(seed^label_mask),ordering(seed^order_mask);
    std::uniform_int_distribution<int> time(0,N-1),label(0,obs.labels()-1);
    auto f=box.initial(outer,seed%2);Result sum{};std::cout<<std::setprecision(14);
    std::cout<<"# L 6 N 6 beta 2.510363 k 2 seam "<<kind<<" warm "<<warm<<" count "<<count<<" stride "<<stride
             <<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<'\n'<<"# sweep "<<columns<<'\n';
    for(int it=1;it<=warm+count;++it){
        box.sweep(f,beta,outer);int t=it-warm;if(t<=0||t%stride)continue;
        int o=time(labels),lab=label(labels);auto row=observe(f,grid,obs,ape,o,lab,inner,ordering);
        for(size_t j=0;j<sum.size();++j)sum[j]+=row[j];
        if(t%(stride*block))continue;
        std::cout<<t;for(double& x:sum){std::cout<<' '<<x/block;x=0.;}std::cout<<'\n';
    }
}
