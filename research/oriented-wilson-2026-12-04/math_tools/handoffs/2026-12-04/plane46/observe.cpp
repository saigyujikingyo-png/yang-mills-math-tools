// One spatial cube, complete oriented middle plane and two complete time endpoints.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

namespace {
using boundary::Field;
using boundary::Lattice;
using U64 = std::uint64_t;
constexpr int L=SIDE, V=L*L*L, N=288, stride_centers=6, columns=16;
constexpr double beta=2.299188;
using Point=std::array<double,V>;
using Row=std::array<double,columns>;
struct Geometry {
    std::array<std::array<int,3>,V> coord{},next{},previous{};
    Geometry() {
        for(int x=0;x<V;++x) {
            int s=1;
            for(int d=0;d<3;++d,s*=L) {
                int j=x/s%L;
                coord[x][d]=j;
                next[x][d]=x+s*(j==L-1?1-L:1);
                previous[x][d]=x-s*(j==0?1-L:1);
            }
        }
    }
};
const Geometry geo;
int wrap(int t) {return (t+N)%N;}
int spatial(int t,int x,int d) {return 4*(t*V+x)+1+d;}
U64 mix(U64 x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
Q one_mean(Q staple) {
    double norm=std::sqrt(dot(staple,staple)), k=beta*norm;
    if(norm==0) return Q{};
    double ratio=0;
    for(int i=36;i>=1;--i) ratio=k/(2*(i+1)+k*ratio);
    for(double& v:staple) v*=ratio/norm;
    return staple;
}
double face(const std::array<Q,4>& u) {
    return dot(mul(u[0],u[1]),mul(u[3],u[2]));
}
struct Tile {double raw=0; std::array<double,2> on_axis{};};
Tile tile(const Lattice& box,const Field& field,int t,int x,int a,int n,bool smooth) {
    std::array<int,4> edges={spatial(t,x,a),spatial(t,geo.next[x][a],n),
                            spatial(t,geo.next[x][n],a),spatial(t,x,n)};
    std::array<Q,4> links{};
    for(int i=0;i<4;++i) links[i]=field[edges[i]];
    Tile result;
    result.raw=face(links);
    if(!smooth) return result;
    for(int i=0;i<4;++i) {
        auto selected=links;
        selected[i]=one_mean(box.edge_staple(field,edges[i]));
        result.on_axis[i%2]+=.5*face(selected);
    }
    return result;
}
double pair_deficits(const Tile& u,const Tile& v,bool smooth) {
    if(!smooth) return (1-u.raw)*(1-v.raw);
    return .5*((1-u.on_axis[0])*(1-v.on_axis[1])+(1-u.on_axis[1])*(1-v.on_axis[0]));
}
Point cubes(const Lattice& box,const Field& field,int t,int n,int old,bool smooth) {
    int a=(n+1)%3,b=(n+2)%3,base=(old+1)%L;
    std::array<Tile,V> first{},second{};
    Point result{};
    for(int x=0;x<V;++x) if(geo.coord[x][n]==base) {
        first[x]=tile(box,field,t,x,a,n,smooth);
        second[x]=tile(box,field,t,x,b,n,smooth);
    }
    for(int x=0;x<V;++x) if(geo.coord[x][n]==base)
        result[x]=pair_deficits(first[x],first[geo.next[x][b]],smooth)
                 -pair_deficits(second[x],second[geo.next[x][a]],smooth);
    return result;
}
double rectangle(const Field& field,int t,int x,int a,int b) {
    int xa=geo.next[x][a],xb=geo.next[x][b];
    auto link=[&](int y,int d){return field[spatial(t,y,d)];};
    Q left=mul(mul(link(x,a),link(xa,a)),link(geo.next[xa][a],b));
    Q right=mul(mul(link(x,b),link(xb,a)),link(geo.next[xb][a],a));
    return dot(left,right);
}
void sweep(const Lattice& box,Field& field,int t,int n,int old,Random& rng) {
    for(int x=0;x<V;++x) box.update_edge(field,4*(wrap(t-1)*V+x),beta,rng);
    for(int x=0;x<V;++x) {
        box.update_edge(field,4*(t*V+x),beta,rng);
        if(geo.coord[x][n]!=old)
            for(int d=0;d<3;++d) box.update_edge(field,spatial(t,x,d),beta,rng);
    }
}
struct Arm {Point early{},late{};};
Arm branch(const Lattice& box,Field& field,int t,int n,int old,U64 seed) {
    Arm result;
    Random rng(seed);
    for(int k=1;k<=16;++k) {
        sweep(box,field,t,n,old,rng);
        if(k%4) continue;
        Point g=cubes(box,field,t,n,old,true);
        Point& half=k<=8?result.early:result.late;
        for(int x=0;x<V;++x) half[x]+=.5*g[x];
    }
    return result;
}
void check_pins(const Field& oldfield,const Field& branch,int t,int n,int old) {
    for(int x=0;x<V;++x) for(int d=0;d<3;++d)
        for(int i:{-1,0,1}) if(i!=0 || geo.coord[x][n]==old) {
            int e=spatial(wrap(t+i),x,d);
            if(branch[e]!=oldfield[e]) throw std::logic_error("frozen spatial edge changed");
        }
}
Row sample(const Lattice& box,const Field& field,int ch,int frame,U64 base_seed) {
    const int offset=(ch+frame)%stride_centers;
    const double weight=stride_centers/(N*double(L)*L);
    Row row{};
    const auto id=paired::field_id(field);
    row[0]=id[0];row[1]=id[1];
    Field first=field,second=field;
    for(int i=0;i<N/stride_centers;++i) {
        int t=offset+stride_centers*i, n=(i+frame+ch)%3, old=(i/3+frame+ch)%L;
        int a=(n+1)%3,b=(n+2)%3;
        U64 seed=base_seed+2*i;
        auto g=cubes(box,field,t,n,old,false);
        auto left=cubes(box,field,wrap(t-1),n,old,false);
        auto right=cubes(box,field,wrap(t+1),n,old,false);
        auto u=branch(box,first,t,n,old,mix(seed));
        auto v=branch(box,second,t,n,old,mix(seed+1));
        check_pins(field,first,t,n,old);
        check_pins(field,second,t,n,old);
        for(int x=0;x<V;++x) if(geo.coord[x][n]==(old+1)%L) {
            int y=geo.previous[x][n];
            double old_b=rectangle(field,t,y,a,b)-rectangle(field,t,y,b,a);
            double e=left[x]+right[x], p=.5*(u.early[x]+u.late[x]), q=.5*(v.early[x]+v.late[x]);
            double mean=(p+q)/2;
            std::array<double,14> obs={g[x]*g[x],p*q,old_b*mean,old_b*old_b,e*mean,e*e,
                g[x]*g[x]-p*q,u.early[x]*v.early[x],u.late[x]*v.late[x],(p*p+q*q)/2,
                g[x]*old_b,g[x]*e,old_b*e,g[x]};
            for(std::size_t k=0;k<obs.size();++k) row[2+k]+=weight*obs[k];
        }
    }
    return row;
}
void verify_geometry() {
    Lattice box(L,N,true);
    Random rng(381149); Field field=box.initialize(rng,true),gauged=field;
    int t=3; std::vector<Q> gauge(N*V);
    for(auto& h:gauge) h=rng.haar();
    for(int ti=0;ti<N;++ti) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
        int s=ti*V+x,y=d?ti*V+geo.next[x][d-1]:wrap(ti+1)*V+x;
        gauged[4*s+d]=mul(mul(gauge[s],field[4*s+d]),inverse(gauge[y]));
    }
    for(int n=0;n<3;++n) for(int z=0;z<L;++z) for(bool smooth:{false,true}) {
        auto g=cubes(box,field,t,n,z,smooth),alt=cubes(box,gauged,t,n,z,smooth);
        int a=(n+1)%3,b=(n+2)%3;
        for(int x=0;x<V;++x) {
            if(std::abs(g[x]-alt[x])>1e-13) throw std::logic_error("gauge covariance");
            if(smooth || geo.coord[x][n]!=(z+1)%L) continue;
            auto plaquette=[&](int y,int d) {
                Q p=mul(field[spatial(t,y,d)],field[spatial(t,geo.next[y][d],n)]);
                Q q=mul(field[spatial(t,y,n)],field[spatial(t,geo.next[y][n],d)]);
                return mul(p,inverse(q))[0];
            };
            double direct=(1-plaquette(x,a))*(1-plaquette(geo.next[x][b],a))
                         -(1-plaquette(x,b))*(1-plaquette(geo.next[x][a],b));
            if(std::abs(direct-g[x])>3e-14) throw std::logic_error("bare cube");
            double old=rectangle(field,t,geo.previous[x][n],a,b);
            if(std::abs(old-rectangle(gauged,t,geo.previous[x][n],a,b))>3e-14)
                throw std::logic_error("old rectangle");
        }
    }
}
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--geometry") {verify_geometry();return 0;}
    if(argc!=7) return 2;
    int ch=std::stoi(argv[1]),count=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    U64 offset=paired::stream_offset(L,ch);
    Random rng(std::stoull(argv[5])+offset); U64 fork=std::stoull(argv[6])+offset;
    Lattice box(L,N,true); auto field=box.initialize(rng,ch%2);
    for(int i=0;i<warm;++i) box.sweep(field,beta,rng);
    for(int f=0;f<count;++f) {
        for(int i=0;i<stride;++i) box.sweep(field,beta,rng);
        auto row=sample(box,field,ch,f,fork+1000*f);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
