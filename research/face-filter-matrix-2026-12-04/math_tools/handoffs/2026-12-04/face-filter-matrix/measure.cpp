// Two independent time arms and two old-plane conditional chains on the same Wilson field.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"
namespace face49 {
using boundary::Field;
using boundary::Lattice;
using Seed=std::uint64_t;
constexpr int L=BOX_SIDE, N=288, V=L*L*L;
constexpr double beta=2.299188;
constexpr int step[3]={1,L,L*L};
int wrap(int t){return (t%N+N)%N;}
int coord(int x,int d){return x/step[d]%L;}
int next(int x,int d){return x+step[d]*(coord(x,d)==L-1?1-L:1);}
int link(int t,int x,int d){return 4*(wrap(t)*V+x)+d+1;}
Seed mix(Seed x){
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
// I_2(r)/(r I_1(r)), evaluated by a positive continued fraction including r=0.
double langevin_over_r(double r){
    double rr=r*r, denom=82;
    for(int j=40;j>=2;--j)denom=2*j+rr/denom;
    return 1/denom;
}
struct Moments {double first,second;};
Moments conditioned(const Q& pole,const Q& loop){
    double r=beta*std::sqrt(dot(pole,pole));
    double a=langevin_over_r(r);
    double t=beta*dot(pole,loop);
    double b;
    if(r<.01){
        // (1-4 I_2/(r I_1))/r^2 = 1/24 - r^2/384 + r^4/5760 + O(r^6).
        b=1./24-r*r/384+std::pow(r,4)/5760;
    }else b=(1-4*a)/(r*r);
    return {a*t,a+b*t*t};
}
using Planes=std::array<std::array<double,4>,L>;
Planes planes(const Lattice& box,const Field& f,int t,int n,bool integrate){
    Planes out{};
    for(int x=0;x<V;++x)for(int sign=0;sign<2;++sign){
        int d=(n+sign+1)%3;
        int e=link(t,x,d);
        Q u=f[link(t,next(x,d),n)],v=f[link(t,next(x,n),d)],s=f[link(t,x,n)];
        Q loop=mul(mul(s,v),inverse(u));
        double p=dot(f[e],loop);
        Moments m=integrate?conditioned(box.edge_staple(f,e),loop):Moments{p,p*p};
        auto& a=out[coord(x,n)];
        a[2*sign]+=m.first/L;
        a[2*sign+1]+=m.second/L;
    }
    return out;
}
std::array<double,L> rectangles(const Field& f,int t,int n){
    std::array<double,L> out{};
    for(int x=0;x<V;++x)for(int sign=0;sign<2;++sign){
        int a=(n+sign+1)%3,b=(n+2-sign)%3;
        int xa=next(x,a),xb=next(x,b),xaa=next(xa,a),xab=next(xa,b);
        Q forward=mul(mul(f[link(t,x,a)],f[link(t,xa,a)]),f[link(t,xaa,b)]);
        Q reverse=mul(mul(f[link(t,x,b)],f[link(t,xb,a)]),f[link(t,xab,a)]);
        out[coord(x,n)]+=(sign?-1:1)*dot(forward,reverse)/L;
    }
    return out;
}
double magnetic(const Planes& g){
    double m=0;
    for(const auto& z:g)m+=z[0]-z[2];
    return m/std::sqrt(double(L));
}
void sweep(const Lattice& box,Field& f,int left,int width,Random& rng,
           int center=-1,int n=-1,int k=-1){
    for(int j=0;j<width;++j)for(int x=0;x<V;++x){
        int t=wrap(left+j),e=4*(t*V+x);
        box.update_edge(f,e,beta,rng);
        if(j && !(t==center && coord(x,n)==k))
            for(int d=1;d<=3;++d)box.update_edge(f,e+d,beta,rng);
    }
}
template<class T> void put(const T& a) {
    std::cout.write(reinterpret_cast<const char*>(&a),sizeof(a));
}
void frame(const Lattice& box,const Field& f,int chain,int fr,Seed inner,Seed fork) {
    put(paired::field_id(f));
    Field sample=f;
    for(int cut=0;cut<8;++cut){
        const int t=wrap(36*cut+(fr+chain)%36),n=(chain+fr+cut)%3,k=(chain+3*fr+cut)%L;
        auto center=planes(box,f,t,n,false);
        auto old=rectangles(f,t,n);
        put(center);put(old);
        Seed id=4096ULL*fr+64ULL*cut;
        for(int side:{-1,1})for(int replica=0;replica<2;++replica){
            int lower=side<0?t-6:t;
            // Copying only ten slices also restores all staples used on the boundaries.
            auto reset=[&](int left,int right){
                for(int j=left;j<=right;++j){
                    int off=4*V*wrap(j);
                    std::copy_n(f.begin()+off,4*V,sample.begin()+off);
                }
            };
            reset(t-7,t+7);
            Random rng(mix(inner+id+2*(side>0)+replica));
            std::array<Planes,3> integrals{};
            for(int i=1;i<=24;++i){
                sweep(box,sample,lower,6,rng);
                if(i%3==0)for(int j=1;j<=3;++j){
                    auto current=planes(box,sample,t+side*j,n,true);
                    for(int z=0;z<L;++z)for(int u=0;u<4;++u)
                        integrals[j-1][z][u]+=current[z][u]/8;
                }
            }
            put(integrals);
        }
        for(int replica=0;replica<2;++replica){
            for(int j=-7;j<=7;++j){
                int off=4*V*wrap(t+j);
                std::copy_n(f.begin()+off,4*V,sample.begin()+off);
            }
            Random rng(mix(fork+id+replica));
            std::array<double,4> y{};
            for(int i=1;i<=32;++i){
                sweep(box,sample,t-6,12,rng,t,n,k);
                if(i%4==0){
                    std::array<double,3> m{};
                    for(int j=1;j<=3;++j)for(int side:{-1,1})
                        m[j-1]+=.5*magnetic(planes(box,sample,t+side*j,n,false));
                    auto g=planes(box,sample,t,n,false)[(k+1)%L];
                    y[0]+=m[0]/8;y[1]+=(m[0]/256-11*m[1]/64+m[2])/8;
                    y[2]+=(g[0]-g[2])/8;y[3]+=(g[1]-g[3])/8;
                }
            }
            put(y);
        }
    }
}
void fixture(){
    Lattice box(L,N,true);Random rng(53963781);auto f=box.initialize(rng,true),u=f;
    std::vector<Q> gauge(N*V);
    for(auto& g:gauge)g=rng.haar();
    for(int t=0;t<N;++t)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
        int s=t*V+x,v=d?t*V+next(x,d-1):wrap(t+1)*V+x;
        u[4*s+d]=mul(mul(gauge[s],f[4*s+d]),inverse(gauge[v]));
    }
    for(int n=0;n<3;++n){
        auto a=rectangles(f,0,n),b=rectangles(u,0,n);
        for(int z=0;z<L;++z)if(std::abs(a[z]-b[z])>1e-12)throw std::runtime_error("old gauge");
        for(bool cond:{false,true}){
            auto aa=planes(box,f,0,n,cond),bb=planes(box,u,0,n,cond);
            for(int z=0;z<L;++z)for(int i=0;i<4;++i)
                if(std::abs(aa[z][i]-bb[z][i])>1e-12)throw std::runtime_error("face gauge");
        }
    }
    for(double r:{0.0,.001,.01,1.0,7.0,13.795128})
        if(r>0 && std::abs(langevin_over_r(r)-std::cyl_bessel_i(2,r)/(r*std::cyl_bessel_i(1,r)))>2e-14)
            throw std::runtime_error("Bessel quadrature");
    auto copy=f;Random heat(725);sweep(box,copy,-6,12,heat,0,2,1);
    for(int x=0;x<V;++x)for(int d=0;d<3;++d)
        if((coord(x,2)==1 && copy[link(0,x,d)]!=f[link(0,x,d)]) ||
            copy[link(-6,x,d)]!=f[link(-6,x,d)] || copy[link(6,x,d)]!=f[link(6,x,d)])
            throw std::runtime_error("pinned old plane or endpoint");
}
}
int main(int argc,char** argv){
    using namespace face49;
    if(argc==2 && std::string(argv[1])=="--fixture"){fixture();return 0;}
    if(argc!=8)return 2;
    int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    Seed offset=paired::stream_offset(L,chain);
    Random rng(std::stoull(argv[5])+offset);
    Seed inner=std::stoull(argv[6])+offset,fork=std::stoull(argv[7])+offset;
    Lattice box(L,N,true);auto f=box.initialize(rng,chain%2);
    for(int i=0;i<warm;++i)box.sweep(f,beta,rng);
    for(int fr=0;fr<frames;++fr){
        for(int i=0;i<stride;++i)box.sweep(f,beta,rng);
        frame(box,f,chain,fr,inner,fork);
    }
    return std::cout?0:3;
}
