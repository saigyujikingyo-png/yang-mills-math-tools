// Re-read the original 8e742267 Wilson streams. No new transition or RNG stream.
#include "z2-frozen-engine.hpp"

struct MagneticPair {
    Three magnetic{};
    Three rectangle{};
};

MagneticPair spatial_words(const Geometry& g, const Field& field, int time) {
    MagneticPair result;
    const int base=time*g.v;
    for(int x=0;x<g.v;++x) {
        const auto link=[&](int site,int direction)->const Q& {
            return field[4*(base+site)+1+direction];
        };
        for(int r=0;r<3;++r) {
            const int k=(r+2)%3, up=g.right[x][k], high=g.right[up][k];
            const Q long_left=mul(link(x,k),link(up,k));
            for(int offset=0;offset<2;++offset) {
                const int axis=(r+offset)%3, right=g.right[x][axis], ru=g.right[right][k];
                const double sign=offset==0 ? 1.0 : -1.0;
                const Q lower=mul(link(x,axis),link(right,k));
                result.magnetic[r]+=sign*dot(lower,mul(link(x,k),link(up,axis)));
                result.rectangle[r]+=sign*dot(mul(lower,link(ru,k)),mul(long_left,link(high,axis)));
            }
        }
    }
    for(int r=0;r<3;++r) {
        result.magnetic[r]/=g.root;
        result.rectangle[r]/=g.root;
    }
    return result;
}

int main(int argc,char** argv) {
    if(argc!=3) return 2;
    const int side=std::stoi(argv[1]), chain=std::stoi(argv[2]);
    if((side!=4 && side!=6) || chain<0 || chain>=32) return 3;
    Geometry g(side);
    Lattice box(side,nt,true);
    Random rng(95383511820843ULL+1000000007ULL*side+1000003ULL*chain);
    Field field=box.initialize(rng,chain%2);
    for(int i=0;i<320;++i) box.sweep(field,beta,rng);
    for(int i=0;i<96;++i) {
        for(int j=0;j<5;++j) box.sweep(field,beta,rng);
        for(int time=0;time<nt;++time) {
            const auto words=spatial_words(g,field,time);
            for(const auto& row : {words.magnetic,words.rectangle})
                std::cout.write(reinterpret_cast<const char*>(row.data()),3*sizeof(double));
        }
    }
    return std::cout.good() ? 0 : 4;
}
