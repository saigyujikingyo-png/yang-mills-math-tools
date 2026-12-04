#define RECT_OBSERVER_LIBRARY
#include "../joint-rectangle/observer.cpp"

namespace prefix {
using Local=std::array<double,4>;
using PerSite=std::array<std::array<Local,2>,3>;
using Gram=std::array<double,6>;

template<int period>
std::array<double,10> measure(const Geometry& g,const Lattice& box,const Field& field) {
    Gram cost{};
    std::array<Three,period> magnetic{},rectangle{};
    for(int t=0;t<period;++t) {
        std::vector<PerSite> sites(g.v);
        std::vector<std::array<Q,3>> st(g.v);
        auto link=[&](int i,int a)->const Q&{ return field[4*(g.v*t+i)+a+1]; };
        for(int i=0;i<g.v;++i)for(int a=0;a<3;++a)
            st[i][a]=box.edge_staple(field,4*(g.v*t+i)+a+1);
        for(int a=0;a<3;++a)for(int b=a+1;b<3;++b) {
            std::vector<rect::Tile> tiles(g.v);
            for(int i=0;i<g.v;++i) {
                const int ia=g.right[i][a],ib=g.right[i][b];
                tiles[i]=rect::tile({link(i,a),link(ia,b),link(ib,a),link(i,b)},
                                    {st[i][a],st[ia][b],st[ib][a],st[i][b]});
            }
            for(int flip=0;flip<2;++flip) {
                const int ax=flip?b:a,vert=flip?a:b,tag=(vert+1)%3;
                const int low=flip?1:2, high=flip?3:0;
                for(int i=0;i<g.v;++i) {
                    const int j=g.right[i][vert];
                    const auto& p=tiles[i];const auto& q=tiles[j];
                    const Q& seam=link(j,ax);
                    sites[i][tag][ax==tag?0:1]=Local{(p.face+q.face)/2,dot(p.detour[low],q.detour[high]),
                        (dot(seam,p.integrated[low])+dot(seam,q.integrated[high]))/2,
                        dot(p.integrated[low],q.integrated[high])};
                }
            }
        }
        for(int tag=0;tag<3;++tag)for(int i=0;i<g.v;++i) {
            int j=i;
            for(int k=0;k<g.l/2;++k)j=g.right[g.right[j][tag]][(tag+1)%3];
            const auto& p=sites[i][tag][0];const auto& q=sites[j][tag][1];
            Local d{};
            for(int k=0;k<4;++k)d[k]=p[k]-q[k];
            magnetic[t][tag]+=d[0]/g.root;rectangle[t][tag]+=d[1]/g.root;
            for(int block=0;block<=1;++block) {
                cost[3*block]+=d[2*block]*d[2*block];
                cost[3*block+1]+=d[2*block]*d[2*block+1];
                cost[3*block+2]+=d[2*block+1]*d[2*block+1];
            }
        }
    }
    std::array<double,10> out{};
    for(int k=0;k<6;++k)out[k]=cost[k]/(3.*g.v*period);
    for(int j=0;j<3;++j)for(int t=0;t<period;++t)for(int tag=0;tag<3;++tag)
        out[6+j]+=magnetic[t][tag]*magnetic[(t+j)%period][tag]/(3.*period);
    for(int t=0;t<period;++t)for(int tag=0;tag<3;++tag)
        out[9]+=magnetic[t][tag]*rectangle[t][tag]/(3.*period);
    return out;
}
template<int period> void run(int side,int chain,int frames,int warmup,int stride,U64 seed) {
    Geometry g(side);Lattice box(side,period,true);Random rng(seed);
    Field f=box.initialize(rng,chain%2);
    for(int i=0;i<warmup;++i)box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j) {
        for(int i=0;i<stride;++i)box.sweep(f,beta,rng);
        auto v=measure<period>(g,box,f);
        std::cout.write(reinterpret_cast<const char*>(&v),sizeof(v));
    }
}
}
int main(int argc,char**argv) {
    if(argc!=4)return 2;
    const std::string batch=argv[1];const int side=std::stoi(argv[2]),i=std::stoi(argv[3]);
    if((side!=4 && side!=6) || i<0)return 2;
    if(batch=="train" && i<32)prefix::run<288>(side,i,96,320,5,95383511820843ULL+1000000007ULL*side+1000003ULL*i);
    else if(batch=="small" && i<8)prefix::run<288>(side,i,12,320,5,375408926150917ULL+1000000007ULL*side+1000003ULL*i);
    else if(batch=="hold" && side==4 && i<72)prefix::run<224>(4,i,64,480,6,839220314701351ULL+1000003ULL*i);
    else return 2;
    return std::cout.good()?0:4;
}
