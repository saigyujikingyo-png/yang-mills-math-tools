// Read-only observer on the pinned Wilson heat-bath trajectories.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "../../../../scalar/mixed_paired_free_arc_boundary.cpp"
#include "../paired-prefix/field.hpp"

#ifdef STRATA_SMOOTH
#include "tile39.hpp"
#endif
namespace {
constexpr int nt=288, words=5, times=3;
#ifdef STRATA_SMOOTH
using Row=std::array<double,56>;
#else
using Row=std::array<double,55>;
#endif
using Five=std::array<double,words>;
struct Site { double tangent, shear, rect, flat; };
struct Layer { double tangent=0, shear=0, rect=0, flat=0; };

Row observe(int l, const boundary::Field& field, const boundary::Lattice& lattice, int offset) {
    const int volume=l*l*l;
    std::vector<std::array<int,3>> next(volume);
    std::array<int,3> stride{1,l,l*l};
    for(int site=0;site<volume;++site) for(int d=0;d<3;++d)
        next[site][d]=site+(site/stride[d]%l==l-1?1-l:1)*stride[d];
    auto layerid=[&](int t,int n,int z){return (t*3+n)*l+z;};
    auto siteid=[&](int t,int n,int x){return (t*3+n)*volume+x;};
    std::vector<Site> sites(nt*3*volume);
    std::vector<Layer> layers(nt*3*l);
    std::vector<std::array<double,3>> source(nt),bare(nt);
    for(int t=0;t<nt;++t) {
        #ifdef STRATA_SMOOTH
        std::vector<std::array<Q,3>> staples(volume);
        for(int x=0;x<volume;++x) for(int d=0;d<3;++d)
            staples[x][d]=lattice.edge_staple(field,4*(t*volume+x)+d+1);
#endif
        auto link=[&](int x,int d)->const Q&{return field[4*(t*volume+x)+d+1];};
        for(int x=0;x<volume;++x) {
            double face[3][3]{}, rect[3][3]{}, integrated[3][3]{};
            for(int d=0;d<3;++d) for(int e=0;e<3;++e) if(d!=e) {
                const int xd=next[x][d],xe=next[x][e];
                if(d<e) face[e][d]=face[d][e]=dot(mul(link(x,d),link(xd,e)),mul(link(x,e),link(xe,d)));
                #ifdef STRATA_SMOOTH
                if(d<e) integrated[e][d]=integrated[d][e]=rect::tile(
                    {link(x,d),link(xd,e),link(xe,d),link(x,e)},
                    {staples[x][d],staples[xd][e],staples[xe][d],staples[x][e]}).face4;
#endif
                const auto lower=mul(mul(link(x,d),link(xd,d)),link(next[xd][d],e));
                const auto upper=mul(mul(link(x,e),link(xe,d)),link(next[xe][d],d));
                rect[d][e]=dot(lower,upper);
            }
            for(int n=0;n<3;++n) {
                const int a=(n+1)%3,b=(n+2)%3;
                auto& u=sites[siteid(t,n,x)];
                u={face[a][b],face[a][n]-face[b][n],rect[a][n]-rect[b][n],rect[a][b]-rect[b][a]};
                auto& y=layers[layerid(t,n,x/stride[n]%l)];
                y.tangent+=u.tangent/(l*l);
                y.shear+=u.shear/l;
                y.rect+=u.rect/l;
                y.flat+=u.flat/l;
                bare[t][n]+=u.shear;
#ifdef STRATA_SMOOTH
                source[t][n]+=integrated[a][n]-integrated[b][n];
#else
                source[t][n]+=u.shear;
#endif
            }
        }
        for(auto* buf:{&source[t],&bare[t]}) for(auto& v:*buf) v/=std::sqrt(volume);
    }
    Row out{};
    for(int t=0;t<nt;++t) for(int n=0;n<3;++n) {
        const int far=(t+nt/2)%nt;
        for(int old=0;old<l;++old) {
            const int plus=(old+1)%l, minus=(old+l-2)%l;
            const double nearS=layers[layerid(t,n,old)].tangent, farS=layers[layerid(far,n,old)].tangent;
            const double S=(nearS+farS)/2;
            Five g{},mirror{};
            auto reader=[&](int z,Five& v) {
                const auto& layer=layers[layerid(t,n,z)];
                v[0]=layer.shear;
                v[1]=layer.rect-(layer.flat+layers[layerid(t,n,(z+1)%l)].flat)/2-23.*v[0]/16;
                v[2]=(S-.6)*v[0];
                v[4]=(nearS-farS)*v[0]/2;
                for(int x=0;x<volume;++x) if(x/stride[n]%l==old) {
                    const int y=x+(z-old)*stride[n];
                    const double si=(sites[siteid(t,n,x)].tangent+sites[siteid(far,n,x)].tangent)/2;
                    v[3]+=(si-S)*sites[siteid(t,n,y)].shear/l;
                }
            };
            reader(plus,g);
            reader(minus,mirror);
            int k=0;
            for(auto value:g) for(int j=1;j<=times;++j)
                out[k++]+=value*(source[(t+nt-j)%nt][n]+source[(t+j)%nt][n])/2;
            for(int i=0;i<words;++i) for(int j=i;j<words;++j) out[k++]+=g[i]*g[j];
            for(int i=0;i<words;++i) for(int j=i;j<words;++j)
                out[k++]+=(g[i]*mirror[j]+g[j]*mirror[i])/2;
            for(int i=1;i<=times;++i) for(int j=i;j<=times;++j)
                out[k++]+=(source[(t+nt-i)%nt][n]*source[(t+j)%nt][n]
                         +source[(t+nt-j)%nt][n]*source[(t+i)%nt][n])/2;
            out[k++]+=S;
            out[k++]+=S*S;
        }
    }
    for(auto& value:out)value/=3.*nt*l;
    const auto fingerprint=paired::field_id(field);
    out[53]=fingerprint[0];out[54]=fingerprint[1];
    #ifdef STRATA_SMOOTH
    for(int t=0;t<nt;++t) for(int n=0;n<3;++n) {
        const int u=(t+3)%nt;
        const auto& v=t%4==offset?bare:source;
        const auto& z=u%4==offset?bare:source;
        out[55]+=v[t][n]*z[u][n]/(3*nt);
    }
#endif
    return out;
}
}
int main(int argc,char** argv) {
    if(argc!=4 && argc!=5)return 2;
    const bool rank=argc==5 && std::string(argv[4])=="rank";
    if(argc==5 && !rank)return 2;
    const int l=std::stoi(argv[1]),chain=std::stoi(argv[2]),count=std::stoi(argv[3]);
    if((l!=4&&l!=6)||chain<0||chain>=(rank?32:16)||count<1||count>(rank?48:12)||(rank&&l!=6))return 2;
    boundary::Lattice lattice(l,nt,true);
    Random rng((rank?931750642811307ULL:681924130527841ULL)+paired::stream_offset(l,chain));
    auto field=lattice.initialize(rng,chain%2);
    for(int i=0;i<320;++i) lattice.sweep(field,2.299188,rng);
    for(int j=0;j<count;++j) {
        for(int i=0;i<5;++i) lattice.sweep(field,2.299188,rng);
        const auto row=observe(l,field,lattice,(chain+j)%4);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
