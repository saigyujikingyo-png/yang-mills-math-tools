// A conditional spatial observer at interior times, and raw words on every wall.
#define RECT_OBSERVER_LIBRARY
#include "six-observer.hpp"
#define REST_PAIR_LIBRARY
#include "mirror.cpp"

namespace hybrid {
using namespace mirror;
void frame(const Geometry& g,const Lattice& box,const Field& original,int id,int n,U64 base,int draws){
    const int offset=(id+n)%width;
    Field f=original;
    std::deque<Random> streams;
    for(int b=0;b<blocks;++b)streams.emplace_back(mix(base+1000ULL*n+b));
    Samples sums{};
    Cov diag{};
    for(int d=1;d<=draws;++d){
        if(d>1)update(f,box,g.v,offset,streams);
        auto values=rect::observe(g,box,f);
        Samples raw{};
        for(int t=0;t<nt;++t){
            const auto& z=values[t];
            Words inner{};
            for(int a=0;a<3;++a){
                raw[t][0][a]=z[0][a];raw[t][1][a]=z[1][a];
                inner[0][a]=z[2][a];
                inner[1][a]=z[4][a]-(17./16)*(z[3][a]-z[2][a]);
            }
            for(int k=0;k<2;++k){
                double mr=0,mi=0;
                for(int a=0;a<3;++a){mr+=raw[t][k][a]/3;mi+=inner[k][a]/3;}
                for(int a=0;a<3;++a){raw[t][k][a]-=mr;inner[k][a]-=mi;}
            }
            const auto& word=(t%width==offset)?raw[t]:inner;
            for(int k=0;k<2;++k)for(int a=0;a<3;++a)sums[t][k][a]+=word[k][a];
            accumulate(diag,pair(raw[t],raw[t]),1./nt);
        }
        if(d==1){
            if(n==0){
                const auto other=read(f,g);
                for(int t=0;t<nt;++t)for(int k=0;k<2;++k)for(int a=0;a<3;++a)
                    if(std::abs(raw[t][k][a]-other[t][k][a])>2e-13)throw std::logic_error("raw orientation");
            }
            write(all_pairs(raw));
            emit(sums,diag,1,offset);
        }
    }
    emit(sums,diag,draws,offset);
    for(int b=0;b<blocks;++b)for(int x=0;x<g.v;++x)for(int h=1;h<4;++h){
        int e=4*((offset+width*b)*g.v+x)+h;
        if(f[e]!=original[e])throw std::logic_error("boundary changed");
    }
}
}
int main(int argc,char**argv){
    if(argc!=4 && argc!=5)return 2;
    int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    const bool validation=argc==5 && std::string(argv[4])=="validation";
    if(argc==5 && !validation)return 2;
    if((l!=4&&l!=6)||id<0||id>=(validation?48:24)||frames<1||frames>(validation?48:32))return 3;
    const U64 shift=1000000007ULL*l+1000003ULL*id;
    Geometry g(l);Lattice box(l,nt,true);
    Random rng((validation?198175460220791ULL:738294561312711ULL)+shift);
    Field f=box.initialize(rng,id%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,rng);
    for(int k=0;k<frames;++k){
        for(int j=0;j<5;++j)box.sweep(f,beta,rng);
        hybrid::frame(g,box,f,id,k,(validation?841372651220931ULL:116451930728317ULL)+shift,
                      validation?8:6);
    }
    return std::cout.good()?0:4;
}
