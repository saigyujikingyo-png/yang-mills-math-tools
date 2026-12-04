// Use exactly the proved six-edge rectangle and four-edge face integrals.
#define RECT_OBSERVER_LIBRARY
#include "../joint-rectangle/observer.cpp"
#include "../paired-prefix/field.hpp"

using Layer=std::array<double,2>; // raw and conditionally integrated
using Profile=std::array<std::array<Layer,6>,3>;
struct Read {Profile plane{};std::array<Layer,3> mag{},total{};};
using Extra=std::array<double,16>;

Read read(const Geometry& geom,const Lattice& box,const Field& f,int t) {
    Read y;
    const int l=geom.l;
    std::vector<std::array<Q,3>> tabs(geom.v);
    auto link=[&](int x,int a)->const Q& {return f[4*(t*geom.v+x)+a+1];};
    for(int x=0;x<geom.v;++x)for(int a=0;a<3;++a)
        tabs[x][a]=box.edge_staple(f,4*(t*geom.v+x)+a+1);
    for(int a=0;a<3;++a)for(int k=a+1;k<3;++k) {
        const int normal=3-a-k;
        std::vector<rect::Tile> sq(geom.v);
        for(int x=0;x<geom.v;++x) {
            const int xa=geom.right[x][a],xk=geom.right[x][k];
            sq[x]=rect::tile({link(x,a),link(xa,k),link(xk,a),link(x,k)},
                             {tabs[x][a],tabs[xa][k],tabs[xk][a],tabs[x][k]});
            const Layer values={sq[x].face,sq[x].face4};
            for(int d=0;d<2;++d) {
                y.mag[a][d]+=((a+1)%3==k?1.:-1.)*values[d]/geom.root;
                y.mag[k][d]+=((k+1)%3==a?1.:-1.)*values[d]/geom.root;
            }
        }
        for(int orient=0;orient<2;++orient) {
            const int along=orient?a:k,edge=orient?1:2,edge2=orient?3:0;
            const double sign=along==(normal+1)%3?1.:-1.;
            for(int x=0;x<geom.v;++x) {
                const int z=normal==0?x%l:normal==1?x/l%l:x/(l*l);
                const auto& lo=sq[x];
                const auto& hi=sq[geom.right[x][along]];
                y.plane[normal][z][0]+=sign*dot(lo.detour[edge],hi.detour[edge2])/l;
                y.plane[normal][z][1]+=sign*dot(lo.integrated[edge],hi.integrated[edge2])/l;
            }
        }
        for(int z=0;z<l;++z)for(int d=0;d<2;++d)
            y.total[normal][d]+=y.plane[normal][z][d]/std::sqrt(l);
    }
    return y;
}

Extra measure(const Geometry& g,const Lattice& box,const Field& f) {
    Extra r{};
    const int l=g.l;
    std::array<Read,nt> reads{};
    for(int t=0;t<nt;++t)reads[t]=read(g,box,f,t);
    for(int t=0;t<nt;++t)for(int k=0;k<3;++k) {
        const double wt=1./(3*nt*l);
        for(int z=0;z<l;++z) {
            auto q=reads[t].plane[k][z],far=reads[t].plane[k][(z+l/2)%l];
            r[0]+=wt*q[0]*q[0];
            r[1]+=wt*q[0]*far[0];
            r[2]+=wt*q[1]*far[0];
            r[3]+=wt*q[1]*far[1];
            r[4]+=wt*q[1]*q[1];
            for(int dist=1;dist<=2;++dist) {
                const auto other=reads[t].plane[k][(z+dist)%l];
                // At distance one the two faces may share an action plaquette.
                r[4+dist]+=wt*q[1]*other[dist==1?0:1];
            }
        }
        for(int lag=1;lag<=2;++lag) {
            for(int arm:{-1,1}) {
                const int other=(nt+t+arm*lag)%nt;
                auto p=reads[t].total[k], m=reads[other].mag[k];
                const double weight=1./(6*nt*std::sqrt(l));
                int index=7+3*(lag-1);
                r[index]+=weight*p[0]*m[0];
                r[index+1]+=weight*p[1]*m[0];
                r[index+2]+=weight*(lag==1?p[0]*m[1]:p[1]*m[1]);
            }
        }
        r[13]+=reads[t].mag[k][0]*reads[t].mag[k][0]/(3*nt);
    }
    const auto id=paired::field_id(f);
    r[14]=id[0];r[15]=id[1];
    return r;
}

int main(int argc,char**argv) {
    if(argc!=4)return 2;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    if(!paired::admit(l,id,frames))return 2;
    Geometry g(l); Lattice box(l,nt,true);
    Random rng(paired::outer_seed+paired::stream_offset(l,id));
    Field f=box.initialize(rng,id%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<5;++j)box.sweep(f,beta,rng);
        const auto out=measure(g,box,f);
        std::cout.write(reinterpret_cast<const char*>(out.data()),sizeof(out));
    }
    return std::cout.good()?0:3;
}
