// Ordinary Wilson code and single-plaquette conditional integrator are pinned in replay.py.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"
#include <cassert>
#include <deque>

namespace {
constexpr int nt=288, width=4, blocks=nt/width, count=4, draws=12;
constexpr double beta=2.299188;
using boundary::Field;
using boundary::Lattice;
using U64=std::uint64_t;
using Three=std::array<double,3>;
using Four=std::array<double,count>;
using Row=std::array<double,54>;
constexpr Three wave={1./256,-11./64,1.};
int wrap(int x,int n){return (x%n+n)%n;}
U64 mix(U64 x){
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
}
#include "tile.hpp"

namespace {
struct Geometry {
    int l,volume;
    std::array<int,3> stride;
    std::vector<std::array<int,3>> next;
    explicit Geometry(int side):l(side),volume(side*side*side),stride{1,side,side*side},next(volume){
        for(int x=0;x<volume;++x)for(int a=0;a<3;++a)
            next[x][a]=x+stride[a]*(coord(x,a)==l-1?1-l:1);
    }
    int coord(int x,int a)const{return x/stride[a]%l;}
};
struct Plane {
    double mag=0,rect=0,flat=0,wind=0,old=0;
};
using Planes=std::array<std::array<Plane,6>,3>;
using Polar=std::array<Four,3>;
using TimeSeries=std::array<Polar,nt>;
struct TilePair {std::array<Q,4> raw{},mean{};double face=0,face_mean=0;};

TilePair read_tile(const std::array<Q,4>& u,const std::array<Q,4>& h,bool smooth){
    if(smooth){
        const auto tile=rect::tile(u,h);
        return {tile.detour,tile.integrated,tile.face,tile.face4};
    }
    const Q ab=mul(u[0],u[1]),dc=mul(u[3],u[2]);
    const std::array<Q,4> arcs={mul(dc,inverse(u[1])),mul(inverse(u[0]),dc),
                                mul(inverse(u[3]),ab),mul(ab,inverse(u[2]))};
    const double v=dot(ab,dc);
    return {arcs,arcs,v,v};
}

Q one_mean(Q h){
    const double nr=std::sqrt(dot(h,h)),r=beta*nr;
    if(nr==0)return Q{};
    double ratio=0;
    for(int k=36;k>=1;--k)ratio=r/(2*(k+1)+r*ratio);
    for(auto& x:h)x*=ratio/nr;
    return h;
}

void planes(const Geometry& g,const Lattice& box,const Field& f,int t,bool smooth,
            Planes& raw,Planes& mean){
    const int l=g.l,v=g.volume;
    auto edge=[&](int x,int a){return 4*(t*v+x)+1+a;};
    auto link=[&](int x,int a)->const Q&{return f[edge(x,a)];};
    std::vector<std::array<Q,3>> staples(v);
    if(smooth)for(int x=0;x<v;++x)for(int a=0;a<3;++a)
        staples[x][a]=box.edge_staple(f,edge(x,a));
    std::vector<Three> loop(v),projected(v);
    for(int a=0;a<3;++a)for(int start=0;start<v;++start)if(g.coord(start,a)==0){
        Q u=identity,m=identity;
        int x=start;
        for(int j=0;j<l;++j,x=g.next[x][a]){
            u=mul(u,link(x,a));
            if(smooth)m=mul(m,one_mean(staples[x][a]));
        }
        for(int j=0;j<l;++j,x=g.next[x][a]){
            loop[x][a]=u[0];
            projected[x][a]=smooth?m[0]:u[0];
        }
    }
    for(int x=0;x<v;++x)for(int n=0;n<3;++n){
        const int z=g.coord(x,n),a=(n+1)%3,b=(n+2)%3;
        for(int axis:{a,b}){
            const double sign=axis==a?1.:-1.;
            const int tangent=axis==a?b:a;
            for(int k=0;k<2;++k){
                const int y=g.next[x][k?tangent:n];
                const double direct=loop[x][axis]*loop[y][axis];
                const double integrated=(projected[x][axis]*loop[y][axis]+loop[x][axis]*projected[y][axis])/2;
                (k?raw[n][z].old:raw[n][z].wind)+=sign*direct/l;
                (k?mean[n][z].old:mean[n][z].wind)+=sign*integrated/l;
            }
        }
    }
    std::vector<TilePair> tiles(v);
    for(int a=0;a<3;++a)for(int b=a+1;b<3;++b){
        int normal=3-a-b;
        for(int x=0;x<v;++x){
            const int xa=g.next[x][a],xb=g.next[x][b];
            tiles[x]=read_tile({link(x,a),link(xa,b),link(xb,a),link(x,b)},
                     {staples[x][a],staples[xa][b],staples[xb][a],staples[x][b]},smooth);
        }
        for(int x=0;x<v;++x)for(int k=0;k<2;++k){
            auto& p=k?mean:raw;
            const auto& tile=tiles[x];
            const auto& along_a=tiles[g.next[x][a]];
            const auto& along_b=tiles[g.next[x][b]];
            const auto& path=k?tile.mean:tile.raw;
            const auto& high_a=k?along_a.mean:along_a.raw;
            const auto& high_b=k?along_b.mean:along_b.raw;
            const double long_a=dot(path[1],high_a[3]),long_b=dot(path[2],high_b[0]);
            const double pol=((normal+1)%3==a)?1.:-1.;
            p[normal][g.coord(x,normal)].flat+=pol*(long_a-long_b)/l;
            for(int n:{a,b}){
                auto& plane=p[n][g.coord(x,n)];
                const int transverse=n==a?b:a;
                const double sign=((n+1)%3==transverse)?1.:-1.;
                plane.rect+=sign*(transverse==a?long_a:long_b)/l;
                plane.mag+=sign*(k?tile.face_mean:tile.face)/l;
            }
        }
    }
}
Four words(const Planes& p,int l,int n,int z,int dir){
    const int near=wrap(z+dir,l),far=wrap(z+2*dir,l);
    // Positive-link representatives for crossing plaquettes and horizontal loop pairs.
    const auto& first=p[n][dir>0?near:far];
    return {first.mag,first.rect-(p[n][near].flat+p[n][far].flat)/2-17*first.mag/16,
            first.wind,p[n][z].old};
}
void read(const Geometry& g,const Lattice& box,const Field& f,int offset,
          TimeSeries& series,TimeSeries* bare,Row& out){
    for(int t=0;t<nt;++t){
        Planes raw{},mean{};
        planes(g,box,f,t,t%width!=offset,raw,mean);
        for(int n=0;n<3;++n)for(int z=0;z<g.l;++z){
            const auto v=words(mean,g.l,n,z,1);
            for(int w=0;w<count;++w)series[t][n][w]+=v[w]/g.l;
            if(!bare)continue;
            const auto a=words(raw,g.l,n,z,1),b=words(raw,g.l,n,z,-1);
            for(int w=0;w<count;++w)(*bare)[t][n][w]+=a[w]/g.l;
            int col=12;
            const double scale=1./(2*nt*3*g.l);
            for(int i=0;i<count;++i)for(int j=i;j<count;++j){
                out[col]+=scale*(a[i]*a[j]+b[i]*b[j]);
                out[col+10]+=scale*(a[i]*b[j]+b[i]*a[j]);
                ++col;
            }
        }
    }
}
void update(const Geometry& g,const Lattice& box,Field& f,int offset,std::deque<Random>& streams){
    for(int b=0;b<blocks;++b)for(int pos=0;pos<width;++pos){
        const int t=wrap(offset+width*b+pos,nt);
        for(int x=0;x<g.volume;++x){
            const int e=4*(t*g.volume+x);
            box.update_edge(f,e,beta,streams[b]);
            if(pos)for(int a=1;a<=3;++a)box.update_edge(f,e+a,beta,streams[b]);
        }
    }
}
Row frame(const Geometry& g,const Lattice& box,const Field& parent,int chain,int fr,U64 inner){
    const int offset=(chain+fr)%width;
    Field f=parent;
    std::deque<Random> streams;
    for(int b=0;b<blocks;++b)streams.emplace_back(mix(inner+1000ULL*fr+b));
    TimeSeries mean{},bare{};
    Row out{};
    for(int d=0;d<draws;++d){
        if(d)update(g,box,f,offset,streams);
        TimeSeries curr{};
        read(g,box,f,offset,curr,d==0?&bare:nullptr,out);
        for(int t=0;t<nt;++t)for(int n=0;n<3;++n)for(int w=0;w<count;++w)
            mean[t][n][w]+=curr[t][n][w]/draws;
    }
    const double root=std::sqrt(g.l);
    for(int b=0;b<blocks;++b)for(int n=0;n<3;++n){
        const int t=offset+width*b;
        for(int j=1;j<=3;++j)for(int dir:{-1,1}){
            const auto& x=mean[wrap(t+dir*(j/2),nt)][n];
            const auto& y=mean[wrap(t-dir*(j-j/2),nt)][n];
            for(int w=0;w<count;++w)
                out[3*w+j-1]+=root*(x[w]*y[0]+y[w]*x[0])/(4*blocks*3);
        }
        int ix=32;
        Three left{},right{};
        for(int j=1;j<=3;++j){
            left[j-1]=root*mean[wrap(t-j,nt)][n][0];
            right[j-1]=root*mean[wrap(t+j,nt)][n][0];
        }
        double l=0,r=0;
        for(int i=0;i<3;++i){
            l+=wave[i]*left[i];r+=wave[i]*right[i];
            for(int j=i;j<3;++j)
                out[ix++]+=(left[i]*right[j]+right[i]*left[j])/(2*blocks*3);
        }
        out[38]+=l*r/(blocks*3);
    }
    // Original bare zero-, one-, two-step covariances. These also pin orientation and normalization.
    for(int j=0;j<=2;++j)for(int w=0;w<count;++w)for(int t=0;t<nt;++t)for(int n=0;n<3;++n){
        const auto m=(bare[wrap(t-j,nt)][n][0]+bare[wrap(t+j,nt)][n][0])/2;
        out[39+4*j+w]+=root*bare[t][n][w]*m/(3*nt);
    }
    out[51]=g.l;
    const auto id=paired::field_id(parent);
    out[52]=id[0];out[53]=id[1];
    return out;
}
}

#ifndef WINDING_READER_LIBRARY
int main(int argc,char** argv){
    if(argc!=5)return 2;
    const int side=std::stoi(argv[1]),chain=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    const std::string mode=argv[4];
    if((side!=4&&side!=6)||chain<0||chain>=32||frames<1||frames>32||
        (mode!="new"&&mode!="fixture"))return 2;
    Geometry g(side);Lattice box(side,nt,true);
    const auto offset=paired::stream_offset(side,chain);
    Random rng((mode=="new"?425613094147157ULL:681924130527841ULL)+offset);
    auto f=box.initialize(rng,chain%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i){
        for(int j=0;j<5;++j)box.sweep(f,beta,rng);
        const auto values=frame(g,box,f,chain,i,927421602140361ULL+offset);
        std::cout.write(reinterpret_cast<const char*>(values.data()),sizeof(values));
    }
    return std::cout.good()?0:3;
}
#endif
