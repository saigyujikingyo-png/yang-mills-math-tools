// Independent three-layer time blocks and a fully integrated winding-pair reader.
#include "magnetic.hpp"
#include "cell.hpp"
#include <fstream>

namespace experiment {
using namespace denominator;
constexpr int step=3, count=N/step;
constexpr int shifts[3]={1,L,L*L};
using Words=std::array<double,3>; // M, Q, h in one common shear polarization
using AllWords=std::array<Words,3>;
using PlaneData=std::array<std::array<Words,L>,3>; // raw h, raw q(z,z+1), integrated q(z,z+1)
struct Slice {PlaneData plane{}; AllWords words{};};
using Slab = std::array<AllWords,2>;
using Walls=std::array<Magnetic,count>;
using InteriorWords=std::array<Slab,count>;
using Staples=std::array<std::array<Q,3>,V>;
using cell::Matrix;

double pair_value(const Field& f,const Staples& h,int t,int x,int axis,int sep) {
    Matrix motion{};
    for (int k=0;k<L;++k) {
        const int y=next(x,sep), xp=next(x,axis);
        auto m=cell::link_pair(f[edge(t,x,axis)],f[edge(t,y,axis)],h[x][axis],h[y][axis],
                               f[edge(t,x,sep)],f[edge(t,xp,sep)]);
        motion=k ? cell::multiply(motion,m) : m;
        x=xp;
    }
    return cell::trace(motion);
}

double winding(const Field& f,int t,int x,int axis) {
    Q value=identity;
    for (int k=0;k<L;++k,x=next(x,axis)) value=mul(value,f[edge(t,x,axis)]);
    return value[0];
}

Slice measure_slice(const Lattice& box,const Field& f,int t,bool also_mag,bool also_raw) {
    Slice s;
    Staples staples{};
    for (int x=0;x<V;++x) for (int d=0;d<3;++d)
        staples[x][d]=box.edge_staple(f,edge(t,x,d));
    for (int d=0;d<3;++d) for (int sep=0;sep<3;++sep) if (d!=sep) {
        const int rem=3-d-sep;
        const double qsign=d==(sep+1)%3 ? 1.:-1.;
        const double hsign=d==(rem+1)%3 ? 1.:-1.;
        for (int z=0;z<L;++z) for (int j=0;j<L;++j) {
            const int x=z*shifts[sep]+j*shifts[rem];
            const double both=pair_value(f,staples,t,x,d,sep);
            s.plane[sep][z][2]+=qsign*both;
            s.words[sep][1]+=qsign*both/L;
            s.words[rem][2]+=hsign*both/L;
            if (also_raw) {
                const double raw=winding(f,t,x,d)*winding(f,t,next(x,sep),d);
                s.plane[sep][z][1]+=qsign*raw;
                s.plane[rem][j][0]+=hsign*raw;
            }
        }
    }
    if (also_mag) {
        Magnetic planes{};
        for (int a=0;a<3;++a) for (int b=a+1;b<3;++b) for (int x=0;x<V;++x) {
            const int xa=next(x,a),xb=next(x,b);
            const std::array<Q,4> u={f[edge(t,x,a)],f[edge(t,xa,b)],f[edge(t,xb,a)],f[edge(t,x,b)]};
            const std::array<Q,4> h={staples[x][a],staples[xa][b],staples[xb][a],staples[x][b]};
            planes[3-a-b]+=integrated(u,h);
        }
        for (int n=0;n<3;++n)
            s.words[n][0]=(planes[(n+2)%3]-planes[(n+1)%3])/std::sqrt(double(V));
    }
    return s;
}

void sweep_three(const Lattice& box,Field& f,int left,Random& rng) {
    for (int k=0;k<step;++k) for (int x=0;x<V;++x) {
        const int e=4*site(left+k,x);
        box.update_edge(f,e,beta,rng);
        if (k) for (int d=1;d<=3;++d) box.update_edge(f,e+d,beta,rng);
    }
}

template <class T> void write(const T& v) {
    std::cout.write(reinterpret_cast<const char*>(&v),sizeof(v));
}

void sample_frame(const Lattice& box,const Field& parent,int ch,int fr,int draws,U64 seed) {
    const auto id=paired::field_id(parent);
    write(std::array<double,2>{double(id[0]),double(id[1])});
    const int first=(ch+fr)%step;
    std::array<Slice,N> parent_slices{};
    for (int t=0;t<N;++t) {
        const bool interior=wrap(t-first)%step!=0;
        parent_slices[t]=measure_slice(box,parent,t,interior,true);
        write(parent_slices[t].plane);
    }
    Walls walls{};
    InteriorWords interior{};
    Field scratch=parent;
    for (int b=0;b<count;++b) {
        const int t=first+step*b;
        walls[b]=read(box,parent,t,0);
        Random rng(mix(seed+b));
        for (int i=0;i<draws;++i) {
            if (i) sweep_three(box,scratch,t,rng);
            for (int d=1;d<step;++d) {
                const int when=wrap(t+d);
                const auto data=i ? measure_slice(box,scratch,when,true,false).words
                                  : parent_slices[when].words;
                for (int n=0;n<3;++n) for (int w=0;w<3;++w)
                    interior[b][d-1][n][w]+=data[n][w]/draws;
            }
        }
    }
    write(walls);
    write(interior);
}
}
#include "fixtures.hpp"
int main(int argc,char** argv) {
    using namespace experiment;
    if (argc==2 && std::string(argv[1])=="--fixture") {fixtures::run(); return 0;}
    if (argc!=6) return 2;
    const int ch=std::stoi(argv[1]),frames=std::stoi(argv[2]),draws=std::stoi(argv[3]);
    const U64 seed=std::stoull(argv[4])+paired::stream_offset(L,ch);
    Lattice box(L,N,true);
    Field f(4*N*V);
    std::ifstream source(argv[5],std::ios::binary);
    for (int fr=0;fr<frames;++fr) {
        if (!source.read(reinterpret_cast<char*>(f.data()),f.size()*sizeof(Q))) return 3;
        sample_frame(box,f,ch,fr,draws,seed+1000ULL*fr);
    }
    return std::cout ? 0:4;
}
