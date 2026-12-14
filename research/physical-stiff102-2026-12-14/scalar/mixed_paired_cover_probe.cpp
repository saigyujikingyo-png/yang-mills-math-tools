// Two genuine halves of the 12^3 x 6 Wilson circle at fixed common endpoints.
#define main original_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main
#include <fstream>

namespace cover_probe {
constexpr int L=12,T=6,V=L*L*L;
constexpr double beta=2.299188, center=.60;
using Pair=std::array<double,2>;
using Sites=std::array<std::vector<double>,2>;

int forward(int t,int x,int mu) {
    if(mu==0) return ((t+1)%T)*V+x;
    int stride=mu==1?1:(mu==2?L:L*L);
    return t*V+x+(x/stride%L==L-1?1-L:1)*stride;
}

double face(const std::vector<Q>& u,int t,int x,int mu,int nu) {
    const int s=t*V+x;
    Q a=mul(u[4*s+mu],u[4*forward(t,x,mu)+nu]);
    Q b=mul(u[4*s+nu],u[4*forward(t,x,nu)+mu]);
    return dot(a,b);
}

Sites read(const std::vector<Q>& u,int offset) {
    Sites obs{std::vector<double>(V,-center),std::vector<double>(V,-center)};
    for(int j=0;j<2;++j) {
        int t=(offset+1+3*j)%T, next=(t+1)%T;
        for(int x=0;x<V;++x) {
            double electric=0,magnetic=0;
            for(int d=1;d<=3;++d) {
                electric+=face(u,t,x,0,d);
                for(int e=d+1;e<=3;++e)
                    magnetic+=face(u,t,x,d,e)+face(u,next,x,d,e);
            }
            obs[j][x]+=(2*electric+magnetic)/12;
        }
    }
    return obs;
}

void verify() {
    Random rng(13019831);
    Slab box(L,T,0,rng,true,true);
    auto u=box.snapshot();
    double total=0;
    for(int o=0;o<3;++o){
        auto f=read(u,o);
        for(const auto& h:f) for(double z:h) total+=z+center;
    }
    if(std::abs(total/(T*V) - (1-box.action()/(6*T*V)))>3e-13)
        throw std::runtime_error("six-orientation action normalization");
    std::vector<Q> v(u.size()),g(T*V);
    for(auto& q:g)q=rng.haar();
    for(int t=0;t<T;++t)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
        int s=t*V+x, next=forward(t,x,d);
        v[4*s+d]=mul(mul(g[s],u[4*s+d]),inverse(g[next]));
    }
    auto expected=read(u,0), transformed=read(v,0);
    for(int h=0;h<2;++h)for(int x=0;x<V;++x)
        if(std::abs(expected[h][x]-transformed[h][x])>3e-14)
            throw std::runtime_error("gauge invariance");
    for(int t=0;t<T;++t)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
        int st=((T-t-(d==0))%T)*V+x;
        v[4*(t*V+x)+d]=d==0?inverse(u[4*st+d]):u[4*st+d];
    }
    transformed=read(v,0);
    for(int h=0;h<2;++h)for(int x=0;x<V;++x)
        if(std::abs(expected[h][x]-transformed[1-h][x])>3e-14)
            throw std::runtime_error("time reflection");
    box.sweep(beta,rng,0,3);
    v=box.snapshot();
    for(int e=0;e<int(u.size());++e){
        bool fixed=(e%4!=0 && (e/(4*V))%3==0);
        if((u[e]==v[e])!=fixed)throw std::runtime_error("frozen endpoints");
    }
    std::cout<<"periodic action, time reflection, gauge invariance, fixed endpoints verified\n";
}

void write_snapshot(const std::vector<Q>& u,const std::string& path) {
    std::ofstream out(path,std::ios::binary);
    for(const Q& q:u)for(double d:q){float item=d;out.write((char*)&item,sizeof(item));}
    if(!out)throw std::runtime_error("snapshot write failed");
}

void sample(int chain,int warm,int draws,const std::string& folder) {
    const bool hot=chain%2;
    Random outer(202611291483ULL+92473*chain), inner(745126892903ULL+139939*chain);
    Slab box(L,T,0,outer,hot,true);
    for(int i=0;i<warm;++i)box.sweep(beta,outer);
    std::cout<<"chain,hot,draw,offset,k,m1,m2,local2,localcross,wall2,wallcross\n"
             <<std::setprecision(16);
    for(int d=0;d<draws;++d){
        for(int j=0;j<3;++j)box.sweep(beta,outer);
        int offset=(chain+d)%3;
        Sites sum{std::vector<double>(V,0.),std::vector<double>(V,0.)};
        for(int it=0;it<8;++it) {
            if(it)box.sweep(beta,inner,offset,3);
            auto u=box.snapshot();
            if(it==0 && (d==draws/4 || d==3*draws/4) && !folder.empty())
                write_snapshot(u,folder+"/chain"+std::to_string(chain)+"_draw"+std::to_string(d)+".f32");
            auto f=read(u,offset);
            for(int j=0;j<2;++j)for(int x=0;x<V;++x)sum[j][x]+=f[j][x];
            int k=it+1;
            if(k==1 || k==2 || k==4 || k==8) {
                Pair mean{};
                double local2=0,cross=0;
                for(int x=0;x<V;++x){
                    double a=sum[0][x]/k,b=sum[1][x]/k;
                    mean[0]+=a/V;mean[1]+=b/V;
                    local2+=(a*a+b*b)/(2*V);cross+=a*b/V;
                }
                std::cout<<chain<<','<<hot<<','<<d<<','<<offset<<','<<k<<','
                         <<mean[0]<<','<<mean[1]<<','<<local2<<','<<cross<<','
                         <<(mean[0]*mean[0]+mean[1]*mean[1])/2<<','<<mean[0]*mean[1]<<'\n';
            }
        }
    }
}
}

int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){cover_probe::verify();return 0;}
    if(argc!=5)throw std::invalid_argument("chain warm draws snapshot-directory");
    cover_probe::sample(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),argv[4]);
}
