// Ordinary isotropic Wilson fields; all three equivalent spatial shear pairs share a frame.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <iomanip>

namespace {
using Words=std::array<double,4>;
constexpr int side=4, period=224, vol=side*side*side;
constexpr double beta=2.299188;

struct Geometry {
    int nt;
    std::vector<std::array<int,4>> next;
    explicit Geometry(int t):nt(t),next(t*vol) {
        for(int s=0;s<nt*vol;++s) for(int d=0;d<4;++d) {
            int stride=std::array<int,4>{vol,1,side,side*side}[d], length=d?side:nt;
            next[s][d]=s+stride*((s/stride)%length==length-1?1-length:1);
        }
    }
    void observe(const boundary::Field& u) const {
        std::vector<std::array<Words,3>> h(nt);
        std::vector<std::array<double,3>> electric(nt),bond(nt),source(nt);
        const auto wrap=[&](int t){return (t+nt)%nt;};
        for(int s=0;s<nt*vol;++s) {
            int t=s/vol;
            auto face=[&](int i,int j) {
                return dot(mul(u[4*s+i],u[4*next[s][i]+j]),mul(u[4*s+j],u[4*next[s][j]+i]));
            };
            auto rectangle=[&](int short_dir,int long_dir) {
                int i=short_dir,j=long_dir;
                int right=next[s][i], up=next[s][j];
                Q front=mul(mul(u[4*s+i],u[4*right+j]),u[4*next[right][j]+j]);
                Q back=mul(mul(u[4*s+j],u[4*up+j]),u[4*next[up][j]+i]);
                return dot(front,back);
            };
            double p[4][4]{}, r[4][4]{}, e[4]{};
            for (int i=1;i<=3;++i) {
                e[i]=face(0,i);
                for (int j=i+1;j<=3;++j) {
                    p[i][j]=p[j][i]=face(i,j);
                    r[i][j]=rectangle(i,j); r[j][i]=rectangle(j,i);
                }
            }
            for(int a=0;a<3;++a) {
                int i=a+1,j=(a+1)%3+1,k=(a+2)%3+1;
                double x=p[i][k],y=p[j][k];
                Words z={x-y,r[i][k]-r[j][k],r[k][i]-r[k][j],x*x-y*y};
                for(int m=0;m<4;++m) h[t][a][m]+=z[m]/vol;
                electric[t][a]+=(e[i]-e[j])/vol;
            }
        }
        for(int t=0;t<nt;++t) for (int a=0;a<3;++a)
            bond[t][a]=electric[t][a]+(h[t][a][0]+h[wrap(t+1)][a][0])/2;
        for(int t=0;t<nt;++t) for (int a=0;a<3;++a)
            source[t][a]=bond[t][a]-bond[wrap(t+1)][a];
        auto emit=[&](auto fun) {
            double out=0;
            for(int t=0;t<nt;++t) for (int a=0;a<3;++a) out+=fun(t,a);
            std::cout<<','<<out*vol/(3*nt);
        };
        for(int lag=0;lag<=2;++lag) for(int i=0;i<4;++i) for(int j=i;j<4;++j)
            emit([&](int t,int a){return (h[t][a][i]*h[wrap(t+lag)][a][j]+h[t][a][j]*h[wrap(t+lag)][a][i])/2;});
        for(int j=0;j<=3;++j) for(int i=0;i<4;++i)
            emit([&](int t,int a){return h[t][a][i]*(source[wrap(t+j)][a]-source[wrap(t-j-2)][a])/2;});
        for(int j=0;j<=3;++j)
            emit([&](int t,int a){return -source[wrap(t-2)][a]*source[wrap(t+j)][a];});
        std::cout<<'\n';
    }
};
}

int main(int argc,char** argv) {
    bool fixture=argc==2 && std::string(argv[1])=="--fixture";
    if(!fixture && argc!=6) throw std::invalid_argument("chain frames warmup stride seed");
    int nt=fixture?32:period;
    int c=fixture?1:std::stoi(argv[1]), frames=fixture?1:std::stoi(argv[2]);
    int warm=fixture?0:std::stoi(argv[3]), stride=fixture?1:std::stoi(argv[4]);
    if(c<0 || frames<1 || warm<0 || stride<1) throw std::invalid_argument("invalid chain");
    Random rng(fixture?39588597ULL:std::stoull(argv[5])+1000003ULL*c);
    boundary::Lattice lattice(side,nt,true);
    Geometry geometry(nt);
    auto field=lattice.initialize(rng,c%2!=0);
    for(int w=0;w<warm;++w) lattice.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int frame=0;frame<frames;++frame) {
        for(int k=0;k<stride;++k) lattice.sweep(field,beta,rng);
        if(fixture) std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(Q));
        std::cout<<c<<','<<frame;
        geometry.observe(field);
    }
}
