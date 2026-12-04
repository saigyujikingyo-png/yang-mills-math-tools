// Deterministic observers only. The included transition and the outer seeds are pinned.
#include "z2-frozen-engine.hpp"
#include <cassert>
#include <iomanip>

namespace rect {
constexpr int degree=16, depth=36;
using Modes=std::array<double,degree+2>;
using Five=std::array<Three,5>;

Modes ratios(double r) {
    Modes out{};
    double a=0;
    for(int j=depth;j>0;--j) {
        a=r/(2*(j+1)+r*a);
        if(j<=degree+1)out[j]=a;
    }
    out[0]=1;
    for(int j=2;j<=degree+1;++j)out[j]*=out[j-1];
    return out;
}
Modes center_weights() {
    auto c=ratios(beta);
    for(int j=1;j<=degree+1;++j)c[j]*=j+1;
    return c;
}
const Modes center=center_weights();

struct Tile {
    std::array<Q,4> detour{}, integrated{};
    double face=0, face4=0;
};

Q mean_path(const Q& unit,const Q& pole,double axial,double transverse) {
    const double v=dot(unit,pole);
    Q out{};
    for(int k=0;k<4;++k)out[k]=axial*unit[k]+transverse*(pole[k]-v*unit[k]);
    return out;
}

Tile tile(const std::array<Q,4>& link,const std::array<Q,4>& staples) {
    // Links A,B,C,D are bottom, right, top, left, all in a positive coordinate direction.
    auto detours=[](const std::array<Q,4>& q) {
        const Q ab=mul(q[0],q[1]), dc=mul(q[3],q[2]);
        return std::array<Q,4>{mul(dc,inverse(q[1])),mul(inverse(q[0]),dc),
                               mul(inverse(q[3]),ab),mul(ab,inverse(q[2]))};
    };
    Tile out;
    out.detour=detours(link);
    out.face=dot(link[0],out.detour[0]);
    std::array<Q,4> fields{};
    std::array<Modes,4> c{};
    for(int e=0;e<4;++e) {
        for(int i=0;i<4;++i)fields[e][i]=staples[e][i]-out.detour[e][i];
        const double r=std::sqrt(dot(fields[e],fields[e]));
        c[e]=ratios(beta*r);
        if(r>0)for(auto& y:fields[e])y/=r;
        else fields[e]=identity;
    }
    const auto poles=detours(fields);
    std::array<double,5> cosine{},last{},cur{},den{},axial{},last_prime{},prime{},trans{};
    for(int e=0;e<4;++e)cosine[e]=dot(link[e],poles[e]);
    cosine[4]=dot(fields[0],poles[0]); // all four independent external fields
    for(int e=0;e<5;++e) {
        cur[e]=1;
        den[e]=1;
        axial[e]=center[1]/2;
        assert(std::abs(cosine[e])<1.000000000001);
    }
    for(int j=1;j<=degree;++j) {
        const double ab=c[0][j]*c[1][j], cd=c[2][j]*c[3][j];
        const std::array<double,5> tr={c[1][j]*cd,c[0][j]*cd,ab*c[3][j],ab*c[2][j],ab*cd};
        for(int e=0;e<5;++e) {
            const double next=2*cosine[e]*cur[e]-last[e];
            const double dnext=2*(cur[e]+cosine[e]*prime[e])-last_prime[e];
            last[e]=cur[e];cur[e]=next;
            last_prime[e]=prime[e];prime[e]=dnext;
            den[e]+=tr[e]*center[j]*next;
            axial[e]+=tr[e]*(center[j-1]+center[j+1])*next/2;
            trans[e]+=tr[e]*center[j]*dnext;
        }
    }
    for(int e=0;e<5;++e)assert(den[e]>.009 && std::abs(axial[e])<=den[e]+1e-12);
    for(int e=0;e<4;++e)
        out.integrated[e]=mean_path(link[e],poles[e],axial[e]/den[e],trans[e]/(beta*den[e]));
    out.face4=axial[4]/den[4];
    return out;
}

template<int period=nt>
std::array<Five,period> observe(const Geometry& g,const Lattice& box,const Field& f) {
    std::array<Five,period> result{};
    for(int t=0;t<period;++t) {
        std::vector<std::array<Q,3>> tabs(g.v);
        for(int i=0;i<g.v;++i)for(int a=0;a<3;++a)
            tabs[i][a]=box.edge_staple(f,4*(t*g.v+i)+a+1);
        for(int a=0;a<3;++a)for(int k=a+1;k<3;++k) {
            std::vector<Tile> sq(g.v);
            auto link=[&](int site,int axis)->const Q&{return f[4*(t*g.v+site)+axis+1];};
            for(int i=0;i<g.v;++i) {
                const int ia=g.right[i][a], ik=g.right[i][k];
                sq[i]=tile({link(i,a),link(ia,k),link(ik,a),link(i,k)},
                           {tabs[i][a],tabs[ia][k],tabs[ik][a],tabs[i][k]});
            }
            for(int choice=0;choice<2;++choice) {
                const int axis=choice?k:a, vertical=choice?a:k;
                const int e=choice?1:2, g2=choice?3:0;
                const int r=(vertical+1)%3;
                const double sign=axis==r?1.0:-1.0;
                for(int i=0;i<g.v;++i) {
                    const int j=g.right[i][vertical];
                    const auto& lo=sq[i];
                    const auto& hi=sq[j];
                    const Q& seam=link(j,axis);
                    const Q& b=lo.integrated[e];
                    const Q& c=hi.integrated[g2];
                    auto& z=result[t];
                    z[0][r]+=sign*lo.face;
                    z[1][r]+=sign*dot(lo.detour[e],hi.detour[g2]);
                    z[2][r]+=sign*lo.face4;
                    z[3][r]+=sign*(dot(seam,b)+dot(seam,c))/2;
                    z[4][r]+=sign*dot(b,c);
                }
            }
        }
        for(auto& word:result[t])for(double& y:word)y/=g.root;
    }
    return result;
}
}
#ifndef RECT_OBSERVER_LIBRARY
int main(int argc,char**argv) {
    if(argc<3 || argc>4)return 2;
    const int side=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    const int frames=argc==4?std::stoi(argv[3]):96;
    if((side!=4 && side!=6) || chain<0 || chain>=32 || frames<1 || frames>96)return 2;
    Geometry g(side);
    Lattice box(side,nt,true);
    Random random(95383511820843ULL+1000000007ULL*side+1000003ULL*chain);
    Field f=box.initialize(random,chain%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,random);
    for(int l=0;l<frames;++l) {
        for(int j=0;j<5;++j)box.sweep(f,beta,random);
        auto out=rect::observe(g,box,f);
        std::cout.write(reinterpret_cast<const char*>(&out),sizeof(out));
    }
    return std::cout.good()?0:4;
}
#endif
