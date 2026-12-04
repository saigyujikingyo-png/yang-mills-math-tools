// Ordinary isotropic Wilson SU(2); two fixed-end heat-bath branches on the same parent.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

namespace {
using boundary::Field;
using boundary::Lattice;
using U64 = std::uint64_t;
constexpr int L=4, V=64, N=288;
constexpr double beta=2.299188;
constexpr int columns=54;
using Cut=std::array<std::array<double,L>,3>;
using Sums=std::array<double,3>;
using Row=std::array<double,columns>;
constexpr std::array<double,3> template_coeff={1./8,1./64,0};

struct Geometry {
    std::array<std::array<int,3>,V> coord{},next{};
    Geometry() {
        for(int x=0;x<V;++x) {
            int stride=1;
            for(int d=0;d<3;++d) {
                coord[x][d]=x/stride%L;
                next[x][d]=x+stride*(coord[x][d]==L-1 ? 1-L : 1);
                stride*=L;
            }
        }
    }
};
const Geometry geom;
int wrap(int t) {return t%N;}
U64 mix(U64 x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}

Q one_mean(Q staple) {
    const double norm=std::sqrt(dot(staple,staple)), r=beta*norm;
    if(norm==0) return Q{};
    double ratio=0.;
    for (int k=36;k>=1;--k) ratio=r/(2*(k+1)+r*ratio);
    for (double& x:staple) x*=ratio/norm;
    return staple;
}

Cut reader(const Lattice& box, const Field& field, int t, bool smooth) {
    std::array<Sums,V> bare{},hit{};
    for(int d=0;d<3;++d) for(int base=0;base<V;++base) if(!geom.coord[base][d]) {
        int x=base;
        Q a=identity,b=identity;
        for(int i=0;i<L;++i,x=geom.next[x][d]) {
            int edge=4*(t*V+x)+d+1;
            a=mul(a,field[edge]);
            if(smooth) b=mul(b,one_mean(box.edge_staple(field,edge)));
        }
        bare[base][d]=a[0];
        hit[base][d]=smooth ? b[0] : a[0];
    }
    Cut result{};
    for(int n=0;n<3;++n) for(int d=0;d<3;++d) if(n!=d) {
        const double sign=(n+1)%3==d ? 1. : -1.;
        const int other=3-n-d;
        for(int x=0;x<V;++x) if(!geom.coord[x][d]) {
            int a=geom.next[x][n], b=geom.next[x][other];
            double q=0.5*(hit[x][d]*bare[a][d]+bare[x][d]*hit[a][d]);
            double h=0.5*(hit[x][d]*bare[b][d]+bare[x][d]*hit[b][d]);
            result[n][geom.coord[x][n]]+=sign*(q-.5*h);
        }
    }
    return result;
}

Sums mean_cuts(const Cut& cuts) {
    Sums ores{};
    for(int n=0;n<3;++n)
        ores[n]=std::accumulate(cuts[n].begin(),cuts[n].end(),0.)/L;
    return ores;
}

void fixed_sweep(const Lattice& box,Field& field,int wall,int width,Random& rng) {
    for(int u=0;u<width;++u) {
        int t=wrap(wall+u);
        for(int x=0;x<V;++x) {
            int edge=4*(t*V+x);
            box.update_edge(field,edge,beta,rng);
            if(u) for(int d=1;d<4;++d) box.update_edge(field,edge+d,beta,rng);
        }
    }
}

struct Average {Sums all{},early{},late{},first{}; Cut cut{};};
Average fork_leg(const Lattice& box,Field& field,int wall,int s,int burn,int reads,U64 seed) {
    Random rng(seed);
    for(int i=0;i<burn;++i) fixed_sweep(box,field,wall,2*s,rng);
    Average a;
    for(int i=0;i<reads;++i) {
        fixed_sweep(box,field,wall,2*s,rng);
        Cut g=reader(box,field,wrap(wall+s),true);
        Sums v=mean_cuts(g);
        for(int n=0;n<3;++n) {
            for(int z=0;z<L;++z) a.cut[n][z]+=g[n][z]/reads;
            a.all[n]+=v[n]/reads;
            if(i<reads/2) a.early[n]+=v[n]/(reads/2);
            else a.late[n]+=v[n]/(reads-reads/2);
            if(!i) a.first[n]=v[n];
        }
    }
    return a;
}

Row frame(const Lattice& box,const Field& parent,int origin,int burn,int reads,U64 seed,bool width3) {
    Row row{};
    auto id=paired::field_id(parent);
    row[0]=id[0]; row[1]=id[1];
    std::array<Sums,N> raw{};
    for(int t=0;t<N;++t) {
        Cut r=reader(box,parent,t,false);
        raw[t]=mean_cuts(r);
        for(int n=0;n<3;++n) {
            row[3]+=raw[t][n]*raw[t][n]/(3*N);
            for(double g:r[n]) {
                row[2]+=g*g/(3*N*L);
                row[4]+=(g-raw[t][n])*(g-raw[t][n])/(3*N*L);
            }
        }
    }
    for(int width_id=0;width_id<(width3?1:3);++width_id) {
        int s=width3?3:(1<<width_id), width=2*s, offset=origin%width, loc=6+16*width_id;
        double weight=width/(3.*N), kappa=width3?0.:template_coeff[width_id];
        Field lhs=parent,rhs=parent;
        for(int j=0;j<N/width;++j) {
            int wall=offset+j*width;
            U64 key=seed+1000*width_id+2*j;
            auto a=fork_leg(box,lhs,wall,s,burn,reads,mix(key));
            auto b=fork_leg(box,rhs,wall,s,burn,reads,mix(key+1));
            for(int n=0;n<3;++n) {
                const double e=raw[wall][n]+raw[wrap(wall+width)][n],
                    y=raw[wrap(wall+s)][n], l=a.all[n], r=b.all[n];
                const std::array<double,15> items={
                    l*r,(l-kappa*e)*(r-kappa*e),a.early[n]*b.early[n],a.late[n]*b.late[n],
                    l*l,r*r,e*y,e*e,e*(l+r)/2,a.first[n]*b.first[n],
                    y*y,raw[wall][n]*raw[wrap(wall+width)][n],l*y,r*y,y
                };
                for(std::size_t k=0;k<items.size();++k) row[loc+k]+=weight*items[k];
                for(int z=0;z<L;++z) row[loc+15]+=weight*a.cut[n][z]*b.cut[n][z]/L;
            }
            for(int u:{0,width}) {
                int t=wrap(wall+u);
                for(int x=0;x<V;++x) for(int d=1;d<4;++d) {
                    int edge=4*(t*V+x)+d;
                    if(lhs[edge]!=parent[edge] || rhs[edge]!=parent[edge])
                        throw std::logic_error("changed frozen endpoint");
                }
            }
        }
    }
    return row;
}

void geometry_check() {
    Lattice box(L,N,true);
    Random rng(2496852119);
    Field field=box.initialize(rng,true),gauged=field;
    std::vector<Q> h(N*V);
    for(auto& u:h) u=rng.haar();
    for(int t=0;t<N;++t) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
        const int s=t*V+x, target=d ? t*V+geom.next[x][d-1] : wrap(t+1)*V+x;
        gauged[4*s+d]=mul(mul(h[s],field[4*s+d]),inverse(h[target]));
    }
    for(bool integrate:{false,true}) {
        auto got=reader(box,field,3,integrate),tr=reader(box,gauged,3,integrate);
        for(int n=0;n<3;++n) for(int z=0;z<L;++z) {
            if(std::abs(got[n][z]-tr[n][z])>8e-14) throw std::logic_error("gauge");
            if(integrate) continue;
            auto loop=[&](int x,int d) {
                Q p=identity;
                for(int k=0;k<L;++k,x=geom.next[x][d]) p=mul(p,field[4*(3*V+x)+1+d]);
                return p[0];
            };
            double direct=0;
            for(int x=0;x<V;++x) if(geom.coord[x][n]==z) {
                for(int d:{(n+1)%3,(n+2)%3}) {
                    int b=3-n-d;
                    double sign=d==(n+1)%3 ? 1. : -1.;
                    direct+=sign*loop(x,d)*(loop(geom.next[x][n],d)-.5*loop(geom.next[x][b],d))/L;
                }
            }
            if(std::abs(got[n][z]-direct)>2e-13) throw std::logic_error("cut normalization");
        }
    }
    for(int n=0;n<3;++n) {
        Field shifted=field;
        for(int t=0;t<N;++t) for(int x=0;x<V;++x) for(int d=0;d<4;++d)
            shifted[4*(t*V+x)+d]=field[4*(t*V+geom.next[x][n])+d];
        for(bool smooth:{false,true}) {
            Cut a=reader(box,field,7,smooth), b=reader(box,shifted,7,smooth);
            for(int z=0;z<L;++z)
                if(std::abs(b[n][z]-a[n][(z+1)%L])>2e-13) throw std::logic_error("translate");
        }
    }
    for(int s:{1,2,3,4}) {
        Field a=field,b=field;
        Random u(531),v(531),w(283);
        fixed_sweep(box,b,2*s,2*s,w);
        fixed_sweep(box,a,0,2*s,u);
        fixed_sweep(box,b,0,2*s,v);
        for(int t=0;t<2*s;++t) for(int x=0;x<4*V;++x)
            if(a[4*V*t+x]!=b[4*V*t+x]) throw std::logic_error("slab interiors coupled");
    }
}
}

int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--geometry") {geometry_check(); return 0;}
    bool width3=argc==10 && std::string(argv[9])=="--width-three";
    if(argc!=9 && !width3) return 2;
    int ch=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),
        stride=std::stoi(argv[4]),burn=std::stoi(argv[5]),reads=std::stoi(argv[6]);
    if(ch<0 || ch>=32 || frames<=0 || warm<0 || stride<0 || burn<0 || reads<2) return 2;
    U64 offset=paired::stream_offset(L,ch), fork_seed=std::stoull(argv[8])+offset;
    Random rng(std::stoull(argv[7])+offset);
    Lattice box(L,N,true);
    Field field=box.initialize(rng,ch%2);
    for(int k=0;k<warm;++k) box.sweep(field,beta,rng);
    for(int f=0;f<frames;++f) {
        for(int k=0;k<stride;++k) box.sweep(field,beta,rng);
        Row row=frame(box,field,ch+f,burn,reads,fork_seed+10000ULL*f,width3);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
