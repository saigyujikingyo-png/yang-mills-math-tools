// Genuine opposite-arm projections; independent seeds from the path-validation study.
#include "z2-frozen-engine.hpp"

namespace {
struct Orbit {
    const Geometry& geo;
    std::array<std::array<std::vector<int>,2>,3> sites;
    explicit Orbit(const Geometry& g):geo(g) {
        for(int r=0;r<3;r++) for(int parity=0;parity<2;parity++) {
            for(int i=0;i<g.v;i++) {
                const std::array<int,3> x{i%g.l,(i/g.l+parity)%g.l,i/(g.l*g.l)};
                std::array<int,3> y{};
                for(int k=0;k<3;k++) y[(k+r)%3]=x[k];
                sites[r][parity].push_back(y[0]+g.l*y[1]+g.l*g.l*y[2]);
            }
        }
    }
    void transform(const Field& x, Field& y, int r, int parity) const {
        for(int t=0;t<nt;t++) for(int i=0;i<geo.v;i++) {
            int dest=4*(t*geo.v+i),src=4*(t*geo.v+sites[r][parity][i]);
            y[dest]=x[src];
            for(int k=0;k<3;k++) y[dest+k+1]=x[src+(k+r)%3+1];
        }
    }
};
}
int main(int argc,char** argv){
    if(argc!=3) throw std::invalid_argument("usage: confirm side chain");
    int side=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    if((side!=4 && side!=6)||chain<0||chain>=32) throw std::invalid_argument("frozen side/chain");
    Geometry g(side);
    Lattice box(side,nt,true);
    Orbit orbit(g);
    Random rng(95383511820843ULL+1000000007ULL*side+1000003ULL*chain);
    Field f=box.initialize(rng,chain%2), rotated(f.size());
    for(int k=0;k<320;k++) box.sweep(f,beta,rng);
    std::vector<Level> layer(nt);
    std::cout<<std::setprecision(17);
    for(int frame=0;frame<96;frame++){
        for(int k=0;k<5;k++) box.sweep(f,beta,rng);
        Arr<6> sc{},ep{};
        Arr<21> trans{};
        Arr<28> norms{};
        for(int r=0;r<3;r++){
            orbit.transform(f,rotated,r,(frame+chain+r)%2);
            for(int t=0;t<nt;t++) layer[t]=g.level(rotated,t,nt,&box);
            for(int t=0;t<nt;t++){
                auto left=g.reads(layer,t,-1),right=g.reads(layer,t,1);
                Three s{},ls{},rs{};
                for(int j=0;j<3;j++){
                    s[j]=layer[t].s0[j]+layer[t].sp[j]+layer[t].sm[j];
                    ls[j]=layer[t].s0[j]+2*layer[t].sm[j];
                    rs[j]=layer[t].s0[j]+2*layer[t].sp[j];
                }
                double w=1./(3*nt);
                gram(sc.data(),s,s,w);
                outer(trans.data(),right,ls,w/2);
                outer(trans.data(),left,rs,w/2);
                gram(norms.data(),left,right,w);
                auto e=g.endpoints(layer,t);
                gram(ep.data(),e,e,w);
            }
        }
        auto emit=[](const auto& a){for(double x:a) std::cout<<','<<x;};
        std::cout<<chain<<','<<frame;
        emit(sc); emit(trans); emit(norms); emit(ep);
        std::cout<<'\n';
    }
    return 0;
}
