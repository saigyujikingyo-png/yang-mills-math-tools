// A fixed-width outer bridge with a second, width-two midpoint integral.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"
namespace denominator {
using boundary::Field;
using boundary::Lattice;
using U64 = std::uint64_t;
constexpr int L=4, V=64, N=288, width=6, blocks=N/width;
constexpr double beta=2.299188;
constexpr int modes=12, order=6, scale=256;
using Magnetic = std::array<double,3>;
using Interior = std::array<Magnetic,5>;
using Methods = std::array<Interior,3>; // nested, same epochs without nesting, first epoch
using Factors = std::array<double,modes+1>;
int wrap(int t) {return (t+N)%N;}
int site(int t,int x) {return wrap(t)*V+x;}
int edge(int t,int x,int d) {return 4*site(t,x)+1+d;}
int next(int x,int d) {
    constexpr int stride[3]={1,L,L*L};
    return x+stride[d]*(x/stride[d]%L==L-1 ? 1-L : 1);
}
U64 mix(U64 x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
constexpr int limit=modes+order+2;
using LongModes=std::array<double,limit+1>;
LongModes ratios(double r) {
    LongModes g{};
    double cf=0;
    for(int j=55;j>0;--j) {
        cf=r/(2*(j+1)+r*cf);
        if(j<=limit) g[j]=cf;
    }
    g[0]=1;
    for(int j=2;j<=limit;++j) g[j]*=g[j-1];
    return g;
}
struct BesselTable {
    using Cell=std::array<Factors,order+1>;
    std::vector<Cell> cells;
    LongModes coefficient;
    BesselTable():cells(12*scale+1),coefficient(ratios(beta)) {
        for(int j=0;j<=limit;++j) coefficient[j]*=j+1;
        for(unsigned i=0;i<cells.size();++i) {
            auto& cell=cells[i];
            auto moment=ratios(double(i)/scale);
            std::array<double,order+1> denominator{};
            double fact=1;
            for(int k=0;k<=order;++k) {
                denominator[k]=moment[0]/fact;
                for(int j=0;j<=modes;++j) {
                    double value=moment[j]/fact;
                    for(int ell=1;ell<=k;++ell) value-=denominator[ell]*cell[k-ell][j];
                    cell[k][j]=value;
                }
                LongModes raised{};
                for(int j=0;j<limit-k;++j) {
                    raised[j]=((j+2)*moment[j+1]+(j?j*moment[j-1]:0))/(2*(j+1));
                }
                moment=raised;
                fact*=k+1;
            }
        }
    }
    Factors at(double r) const {
        const int i=int(r*scale+.5);
        if(i<0 || unsigned(i)>=cells.size()) throw std::runtime_error("external staple range");
        const double dx=r-double(i)/scale;
        const auto& cell=cells[i];
        Factors out=cell[order];
        for(int k=order-1;k>=0;--k)
            for(int j=1;j<=modes;++j) out[j]=cell[k][j]+dx*out[j];
        out[0]=1;
        return out;
    }
} bessel;

// Complete four-edge local integral. Each external pole omits the common plaquette.
double integrated(const std::array<Q,4>& u,const std::array<Q,4>& staples) {
    const Q ab=mul(u[0],u[1]),dc=mul(u[3],u[2]);
    const std::array<Q,4> detour={mul(dc,inverse(u[1])),mul(inverse(u[0]),dc),
                                  mul(inverse(u[3]),ab),mul(ab,inverse(u[2]))};
    std::array<Q,4> pole;
    std::array<Factors,4> g;
    double normprod=1;
    for(int e=0;e<4;++e) {
        for(int k=0;k<4;++k) pole[e][k]=staples[e][k]-detour[e][k];
        const double norm=std::sqrt(dot(pole[e],pole[e]));
        if(norm==0) return bessel.coefficient[1]/2;
        normprod*=norm;
        g[e]=bessel.at(beta*norm);
    }
    const double x=dot(mul(pole[0],pole[1]),mul(pole[3],pole[2]))/normprod;
    const double twice=2*std::clamp(x,-1.,1.);
    double previous=0,now=1,den=1,num=bessel.coefficient[1]/2;
    for(int j=1;j<=modes;++j) {
        const double newer=twice*now-previous;
        previous=now;now=newer;
        const double w=(g[0][j]*g[1][j])*(g[2][j]*g[3][j])*now;
        den+=w*bessel.coefficient[j];
        num+=w*(bessel.coefficient[j-1]+bessel.coefficient[j+1])/2;
    }
    if(!(den>.009)) throw std::runtime_error("plaquette integral denominator");
    return num/den;
}
#include "local_tile.hpp"
Magnetic read(const Lattice& box,const Field& f,int t,int mode) {
    std::array<std::array<Q,3>,V> staples{};
    if(mode) for(int x=0;x<V;++x) for(int d=0;d<3;++d) staples[x][d]=box.edge_staple(f,edge(t,x,d));
    Magnetic sums{};
    for(int a=0;a<3;++a) for(int b=a+1;b<3;++b) {
        double sum=0;
        for(int x=0;x<V;++x) {
            const int xa=next(x,a),xb=next(x,b);
            std::array<Q,4> u={f[edge(t,x,a)],f[edge(t,xa,b)],f[edge(t,xb,a)],f[edge(t,x,b)]};
            if(!mode) sum+=dot(mul(u[0],u[1]),mul(u[3],u[2]));
            else {
                std::array<Q,4> h={staples[x][a],staples[xa][b],staples[xb][a],staples[x][b]};
                sum+=mode==2 ? local_tile::tile(u,h,true).face4 : integrated(u,h);
            }
        }
        sums[3-a-b]=sum/8;
    }
    // Opposite-axis plane totals: M_n = B_(n,n+1) - B_(n,n+2).
    return {sums[2]-sums[1],sums[0]-sums[2],sums[1]-sums[0]};
}
void sweep(const Lattice& box,Field& f,int left,int size,Random& rng) {
    for(int k=0;k<size;++k) for(int x=0;x<V;++x) {
        int e=4*site(left+k,x);
        box.update_edge(f,e,beta,rng);
        if(k) for(int d=1;d<=3;++d) box.update_edge(f,e+d,beta,rng);
    }
}
Methods slab(const Lattice& box,Field& f,int wall,int epochs,int leaves,Random& rng) {
    Methods total{};
    for(int i=0;i<epochs;++i) {
        sweep(box,f,wall,width,rng);
        Interior single{},nested{};
        for(int k=1;k<width;++k) single[k-1]=read(box,f,wall+k,1);
        nested=single;
        for(int j=1;j<leaves;++j) {
            sweep(box,f,wall+2,2,rng);
            auto m=read(box,f,wall+3,1);
            for(int n=0;n<3;++n) nested[2][n]+=m[n];
        }
        for(double& x:nested[2]) x/=leaves;
        if(!i) total[2]=nested;
        for(int k=0;k<5;++k) for(int n=0;n<3;++n) {
            total[0][k][n]+=nested[k][n]/epochs;
            total[1][k][n]+=single[k][n]/epochs;
        }
    }
    return total;
}
void fixture() {
    Lattice box(L,N,true);
    Random rng(104817461);
    auto f=box.initialize(rng,true),image=f;
    std::vector<Q> transform(N*V);
    for(Q& q:transform) q=rng.haar();
    for(int t=0;t<N;++t) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
        const int s=site(t,x),v=d?site(t,next(x,d-1)):site(t+1,x);
        image[4*s+d]=mul(mul(transform[s],f[4*s+d]),inverse(transform[v]));
    }
    for(int t:{0,1,N-1}) {
        auto raw=read(box,f,t,0),m=read(box,f,t,1),g=read(box,image,t,1),ref=read(box,f,t,2);
        for(int n=0;n<3;++n) {
            double direct=0;
            for(int d:{(n+1)%3,(n+2)%3}) for(int x=0;x<V;++x) {
                auto p=mul(mul(mul(f[edge(t,x,d)],f[edge(t,next(x,d),n)]),
                                     inverse(f[edge(t,next(x,n),d)])),inverse(f[edge(t,x,n)]));
                direct+=(d==(n+1)%3?1.:-1.)*p[0]/8;
            }
            if(std::abs(direct-raw[n])>1e-12 || std::abs(m[n]-g[n])>1e-12 ||
               std::abs(m[n]-ref[n])>1e-12) throw std::runtime_error("source or four-link fixture");
        }
    }
    for(int left:{0,N-3}) for(int size:{2,width}) {
        auto one=f,two=f;
        Random a(39),b(39),c(915);
        sweep(box,two,left+size,width,c);
        sweep(box,two,left,size,b);
        sweep(box,one,left,size,a);
        for(int t=0;t<N;++t) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
            int e=4*site(t,x)+d;
            const int k=wrap(t-left);
            bool movable=k<size && (k>0 || d==0);
            if((movable && one[e]!=two[e]) || (!movable && one[e]!=f[e]))
                throw std::runtime_error("pinned slab exterior or adjacent slab dependence");
        }
    }
    for(int k=0;k<=20000;++k) {
        double x=5*beta*k/20000;
        auto exact=ratios(x);
        auto approx=bessel.at(x);
        for(int j=0;j<=modes;++j) if(std::abs(exact[j]-approx[j])>8e-15)
            throw std::runtime_error("conditional moment table");
    }
}
void historical_fixture() {
    // The earlier measure44 fixture recorded this parent and its bare half M-M moments.
    Lattice box(L,N,true);
    Random rng(681924130527841ULL+paired::stream_offset(L,0));
    auto f=box.initialize(rng,false);
    for(int k=0;k<325;++k) box.sweep(f,beta,rng);
    auto id=paired::field_id(f);
    if(id[0]!=3497659017. || id[1]!=847717426.) throw std::runtime_error("historical parent mismatch");
    std::array<Magnetic,N> values;
    for(int t=0;t<N;++t) values[t]=read(box,f,t,0);
    constexpr std::array<double,3> expected={.07858314777656128,.0037130524447151203,-.008424313312230522};
    for(int j=0;j<=2;++j) {
        double s=0;
        for(int t=0;t<N;++t) for(int n=0;n<3;++n) s+=values[t][n]*values[wrap(t+j)][n];
        if(std::abs(s/(6*N)-expected[j])>4e-13) throw std::runtime_error("historical M-M phases");
    }
}
void frame(const Lattice& box,const Field& parent,int ch,int fr,int epochs,int leaves,U64 seed) {
    auto fp=paired::field_id(parent);
    std::array<double,2> id={double(fp[0]),double(fp[1])};
    std::cout.write(reinterpret_cast<const char*>(id.data()),sizeof(id));
    Field f=parent;
    int first=(ch+fr)%width;
    for(int b=0;b<blocks;++b) {
        Random rng(mix(seed+b));
        auto measured=slab(box,f,first+b*width,epochs,leaves,rng);
        static_assert(sizeof(Methods)==45*sizeof(double));
        std::cout.write(reinterpret_cast<const char*>(&measured),sizeof(measured));
    }
}
}
int main(int argc,char** argv) {
    using namespace denominator;
    if(argc==2 && std::string(argv[1])=="--fixture"){fixture();historical_fixture();return 0;}
    if(argc!=9) return 2;
    int ch=std::stoi(argv[1]),frames=std::stoi(argv[2]),warmup=std::stoi(argv[3]),
        stride=std::stoi(argv[4]),epochs=std::stoi(argv[5]),leaves=std::stoi(argv[6]);
    if(ch<0 || ch>=32 || frames<1 || warmup<0 || stride<0 || epochs<1 || leaves<1) return 2;
    const auto offset=paired::stream_offset(L,ch);
    Random rng(std::stoull(argv[7])+offset);
    auto seed=std::stoull(argv[8])+offset;
    Lattice box(L,N,true);
    auto f=box.initialize(rng,ch%2);
    for(int i=0;i<warmup;++i) box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<stride;++j) box.sweep(f,beta,rng);
        frame(box,f,ch,i,epochs,leaves,seed+1000ULL*i);
    }
    return std::cout?0:3;
}
