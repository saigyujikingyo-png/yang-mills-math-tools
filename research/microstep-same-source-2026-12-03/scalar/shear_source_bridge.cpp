// Conditional means of spatial words and their time-reflected cross moments.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <iomanip>

namespace {
constexpr double beta=2.299188;
using Pair=std::array<double,2>;
using Gram=std::array<double,3>;
constexpr std::array<int,15> lags={0,1,2,3,4,5,6,7,8,9,10,11,12,14,18};

struct MeanLink {
    std::array<double,41> numerator{},denominator{};
    MeanLink() {
        numerator[0]=.25;
        denominator[0]=1.;
        for (int j=1;j<=40;++j) {
            numerator[j]=numerator[j-1]/(j*(j+2));
            denominator[j]=denominator[j-1]/(j*(j+1));
        }
    }
    Q operator()(Q staple) const {
        double x=dot(staple,staple)*beta*beta/4;
        double u=numerator.back(), d=denominator.back();
        for (int j=39;j>=0;--j) { u=u*x+numerator[j]; d=d*x+denominator[j]; }
        for (double& a:staple) a*=beta*u/d;
        return staple;
    }
};

struct Observer {
    int l,t,v;
    std::vector<std::array<int,4>> plus;
    std::vector<int> color;
    MeanLink mean;
    Observer(int side,int period): l(side),t(period),v(l*l*l),plus(t*v),color(v) {
        for (int x=0;x<v;++x) color[x]=(x%l+(x/l)%l)%2;
        for (int s=0;s<t*v;++s) for (int j=0;j<4;++j) {
            const int stride=std::array<int,4>{v,1,l,l*l}[j], length=j==0?t:l;
            plus[s][j]=s+stride*((s/stride)%length==length-1?1-length:1);
        }
    }
    Pair local_words(const boundary::Field& f,const std::vector<Q>& z,int base,int index) const {
        int s=base+index, up=plus[s][3], up2=plus[up][3];
        Pair out{};
        for (int dir=1;dir<=2;++dir) {
            int right=plus[s][dir], ru=plus[right][3], sign=dir==1?1:-1;
            auto a=mul(f[4*s+dir],z[right-base]);
            out[0]+=sign*dot(a,mul(z[index],f[4*up+dir]));
            out[1]+=sign*dot(mul(a,z[ru-base]),mul(mul(z[index],z[up-base]),f[4*up2+dir]));
        }
        return out;
    }
    void run(const boundary::Field& f,const boundary::Lattice& box) const {
        std::vector<Pair> spatial(t);
        std::vector<double> electric(t),bond(t),source(t);
        std::vector<Q> original(v),conditional(v),mixed(v);
        Gram predictable{},residual{};
        for (int n=0;n<t;++n) {
            int base=n*v;
            for (int x=0;x<v;++x) {
                int s=base+x;
                original[x]=f[4*s+3];
                conditional[x]=mean(box.edge_staple(f,4*s+3));
                for(int j=1;j<=2;++j)
                    electric[n]+=(j==1?1.:-1.)*dot(mul(f[4*s],f[4*plus[s][0]+j]),
                                                     mul(f[4*s+j],f[4*plus[s][j]]))/v;
            }
            for (int x=0;x<v;++x) {
                auto obs=local_words(f,original,base,x);
                for (int a=0;a<2;++a) spatial[n][a]+=obs[a]/v;
            }
            for (int c=0;c<2;++c) {
                for (int x=0;x<v;++x) mixed[x]=color[x]==c?conditional[x]:original[x];
                Pair pred{};
                for (int x=0;x<v;++x) {
                    auto obs=local_words(f,mixed,base,x);
                    for (int a=0;a<2;++a) pred[a]+=obs[a]/v;
                }
                int k=0;
                for (int a=0;a<2;++a) for (int b=a;b<2;++b) {
                    predictable[k]+=v*pred[a]*pred[b]/(2*t);
                    residual[k++]+=v*(spatial[n][a]-pred[a])*(spatial[n][b]-pred[b])/(2*t);
                }
            }
        }
        for(int n=0;n<t;++n) bond[n]=electric[n]+(spatial[n][0]+spatial[(n+1)%t][0])/2;
        for(int n=0;n<t;++n) source[n]=bond[n]-bond[(n+1)%t];
        for(const auto& matrix:{predictable,residual}) for(double entry:matrix) std::cout<<','<<entry;
        for(int j:{0,1,2,5,9}) {
            Pair pair{};
            for(int n=0;n<t;++n) for(int a=0;a<2;++a)
                pair[a]+=v*spatial[n][a]*(source[(n+j)%t]-source[(n+t-j-2)%t])/(2*t);
            for(double a:pair) std::cout<<','<<a;
        }
        for(int j:lags) {
            double w=0;
            for(int n=0;n<t;++n) w-=v*source[(n+t-2)%t]*source[(n+j)%t]/t;
            std::cout<<','<<w;
        }
        std::cout<<'\n';
    }
};
}

#ifndef YM_SOURCE_BRIDGE_NO_MAIN
int main(int argc,char** argv) {
    bool fixture=argc==2 && std::string(argv[1])=="--fixture";
    if(!fixture && argc!=8) throw std::invalid_argument("L period chain frames warmup stride seed");
    int l=fixture?4:std::stoi(argv[1]), t=fixture?32:std::stoi(argv[2]);
    int chain=fixture?1:std::stoi(argv[3]), draws=fixture?1:std::stoi(argv[4]);
    int warm=fixture?0:std::stoi(argv[5]), stride=fixture?1:std::stoi(argv[6]);
    if(l<4 || l%2 || t<24 || chain<0 || draws<1 || warm<0 || stride<1)
        throw std::invalid_argument("incompatible geometry or chain");
    Random rng(fixture?39588597ULL:std::stoull(argv[7])+1000000007ULL*l+1000003ULL*chain);
    boundary::Lattice box(l,t,true);
    Observer observe(l,t);
    auto field=box.initialize(rng,chain%2!=0);
    for(int k=0;k<warm;++k) box.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int i=0;i<draws;++i) {
        for(int k=0;k<stride;++k) box.sweep(field,beta,rng);
        if(fixture) std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(Q));
        std::cout<<chain<<','<<i;
        observe.run(field,box);
    }
}
#endif
