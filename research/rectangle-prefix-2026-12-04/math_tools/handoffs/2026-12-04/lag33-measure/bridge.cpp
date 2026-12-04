// Original Wilson heatbath, geometry, and rotation-averaged spatial words.
#include "frozen-words.hpp"
#include <deque>
#include <iomanip>

namespace {
constexpr int width=6, count=nt/width, maxlag=6;
using Word=std::array<Three,2>;
using Levels=std::vector<Word>;
using Triple=std::array<double,3>;
using Moments=std::array<Triple,maxlag+1>;

int wrap(int time) { return (time+nt)%nt; }

Levels measure_words(const Geometry& g,const Field& f) {
    Levels levels(nt);
    for (int t=0;t<nt;++t) {
        auto z=spatial_words(g,f,t);
        double u=(z.rectangle[0]+z.rectangle[1]+z.rectangle[2])/3;
        for (double& x:z.rectangle) x-=u;
        levels[t]={z.magnetic,z.rectangle};
    }
    return levels;
}

void add(Triple& out,const Word& a,const Word& b,double weight) {
    for (int p=0;p<3;++p) {
        out[0]+=weight*a[0][p]*b[0][p]/3;
        out[1]+=weight*(a[0][p]*b[1][p]+a[1][p]*b[0][p])/6;
        out[2]+=weight*a[1][p]*b[1][p]/3;
    }
}

Moments all_translates(const Levels& levels) {
    Moments result{};
    for (int t=0;t<nt;++t)
        for (int lag=0;lag<=maxlag;++lag)
            add(result[lag],levels[t],levels[wrap(t+lag)],1.0/nt);
    return result;
}

// Each slab includes its temporal links at offsets 0,...,width-1;
// only its endpoint spatial links are frozen. Slabs share no free links.
void sweep_slabs(const Geometry& g,const Lattice& box,Field& f,int offset,
                 std::deque<Random>& streams) {
    for (int b=0;b<count;++b)
        for (int j=0;j<width;++j) {
            const int t=wrap(offset+width*b+j);
            for (int i=0;i<g.v;++i) {
                const int edge=4*(g.v*t+i);
                box.update_edge(f,edge,beta,streams[b]);
                if (j>0)
                    for (int h=1;h<=3;++h) box.update_edge(f,edge+h,beta,streams[b]);
            }
        }
}

Moments across_wall(const Levels& sums,const Triple& diag,int draws,int offset) {
    Moments result{};
    for (int h=0;h<3;++h) result[0][h]=diag[h]/draws;
    const double weight=0.5/(count*draws*draws);
    for (int c=offset;c<nt;c+=width)
        for (int lag=1;lag<=maxlag;++lag) {
            int l=lag/2,r=lag-l;
            add(result[lag],sums[wrap(c-l)],sums[wrap(c+r)],weight);
            add(result[lag],sums[wrap(c-r)],sums[wrap(c+l)],weight);
        }
    return result;
}

void observe(const Geometry& g,const Lattice& box,const Field& outer,int id,int frame,U64 base) {
    const int offset=(id+frame)%width;
    Field interior=outer;
    auto levels=measure_words(g,outer);
    const auto raw=all_translates(levels);
    std::deque<Random> streams;
    for (int b=0;b<count;++b) streams.emplace_back(mix(base+1000ULL*frame+b));
    Levels sums(nt);
    Triple diag{};
    std::cout<<id<<','<<frame;
    auto emit=[](const Moments& m) {
        for (const auto& row:m) for (double x:row) std::cout<<','<<x;
    };
    emit(raw);
    for (int d=1;d<=16;++d) {
        if (d>1) {
            sweep_slabs(g,box,interior,offset,streams);
            levels=measure_words(g,interior);
        }
        for (int t=0;t<nt;++t) {
            add(diag,levels[t],levels[t],1.0/nt);
            for (int w=0;w<2;++w)
                for (int k=0;k<3;++k) sums[t][w][k]+=levels[t][w][k];
        }
        if (d==1 || d==4 || d==16) emit(across_wall(sums,diag,d,offset));
    }
    for (int t=offset;t<nt;t+=width)
        for (int i=0;i<g.v;++i)
            for (int h=1;h<=3;++h) {
                int edge=4*(g.v*t+i)+h;
                if (interior[edge]!=outer[edge]) throw std::logic_error("frozen spatial edge moved");
            }
    std::cout<<'\n';
}
}

int main(int argc,char** argv) {
    if (argc!=8 || !std::cout.good()) return 2;
    const int side=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    const int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    if ((side!=4 && side!=6) || id<0 || frames<1 || warm<0 || stride<0) return 3;
    const U64 shift=1000000007ULL*side+1000003ULL*id;
    Random rng(std::stoull(argv[6])+shift);
    Geometry g(side);
    Lattice box(side,nt,true);
    Field f=box.initialize(rng,id%2);
    for (int i=0;i<warm;++i) box.sweep(f,beta,rng);
    std::cout<<std::setprecision(17);
    for (int frame=0;frame<frames;++frame) {
        for (int i=0;i<stride;++i) box.sweep(f,beta,rng);
        observe(g,box,f,id,frame,std::stoull(argv[7])+shift);
    }
    return std::cout.good() ? 0 : 4;
}
