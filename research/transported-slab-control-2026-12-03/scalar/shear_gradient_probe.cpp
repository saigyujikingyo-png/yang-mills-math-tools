// Same three tangent fields as the r1 observer. No internal arm sampling needed.
#include "score-baseline.hpp"
namespace {
using Obs = std::array<double,42>;
using Field = boundary::Field;
Obs measure(const Field& f, BridgeScores& b, const boundary::Lattice& box) {
    const int nt=b.nt;
    b.prepare(f);
    Times times(nt);
    b.add(f,0,1,times);
    VRow old{};
    b.costs(times,old);
    Obs out{};
    std::copy(old.begin()+3, old.begin()+15, out.begin());
    // Conditional covariance of the time link at each spatial vertex.
    struct Cov { Q axis; double transverse,extra; };
    std::vector<Cov> cov(nt*volume);
    for(int site=0;site<nt*volume;++site){
        Q h=box.edge_staple(f,4*site);
        double n=std::sqrt(dot(h,h));
        if(n>0) for(double& x:h)x/=n;
        const double r2=beta*beta*n*n;
        double ratio=0;
        for(int j=40;j>=2;--j)ratio=1/(2*j+r2*ratio);
        cov[site]={h,ratio,1-4*ratio-r2*ratio*ratio};
    }
    std::vector<Poly> vals(nt*volume);
    for(int a=0;a<3;++a) {
        for(int t=0;t<nt;++t) for(const auto& e:b.slices[t][a]){
            Q hm=b.staple(f,e.s,e.mu,0,false),hp=b.staple(f,e.s,e.mu,0,true);
            for(int i=0;i<3;++i)
                vals[e.s][i]=e.center[i]+dot(e.gradient[i],hm)+dot(e.gradient[i],hp);
        }
        for(int t=0;t<nt;++t) for(const auto& e:b.slices[t][a]) {
            const int s=e.s,mu=e.mu,next=b.plus[s][0];
            const auto& other=b.slices[(t+1)%nt][a][s%volume];
            if(other.s!=next || other.mu!=mu) throw std::runtime_error("time orientation");
            const Q left=f[4*s],right=inverse(f[4*b.plus[s][mu]]);
            std::array<Q,3> grad;
            std::array<Q,3> low,high;
            const int prev=b.minus[s][mu],up=b.plus[prev][0];
            const auto& back=b.slices[t][a][prev%volume];
            const auto& rear=b.slices[(t+1)%nt][a][up%volume];
            auto force=[&](const Q& x,const Q& y,const Q& xBack,const Q& yBack){
                auto plus=mul(mul(x,f[4*b.plus[s][mu]]),inverse(y));
                auto minus=mul(mul(inverse(xBack),f[4*prev]),yBack);
                for(int k=0;k<4;++k) plus[k]+=minus[k];
                return plus;
            };
            Poly neighbors=vals[s];
            for(int i=0;i<3;++i){
                grad[i]=mul(mul(left,other.gradient[i]),right);
                low[i]=force(e.gradient[i],f[4*next+mu],back.gradient[i],f[4*up+mu]);
                high[i]=force(f[4*s+mu],other.gradient[i],f[4*prev+mu],rear.gradient[i]);
                for(int j=1;j<=3;++j) if(j!=mu)
                    neighbors[i]+=vals[b.plus[s][j]][i]+vals[b.minus[s][j]][i];
            }
            int z=0;
            auto C=[&](const Q& x,const Q& y){
                const auto& c=cov[s];
                return c.transverse*dot(x,y)+c.extra*dot(x,c.axis)*dot(y,c.axis);
            };
            for(int i=0;i<3;++i) for(int j=i;j<3;++j,++z){
                out[12+z]+=(vals[s][i]*neighbors[j]+vals[s][j]*neighbors[i])/(6*nt);
                out[18+z]+=(vals[s][i]*vals[next][j]+vals[s][j]*vals[next][i])/(6*nt);
                // Stored gradients already contain -beta/sqrt(volume).
                out[24+z]-=(dot(e.gradient[i],grad[j])+dot(e.gradient[j],grad[i]))/(6*nt*beta);
                // Average of two separate projections, one for each parity.
                out[30+z]+=(C(low[i],low[j])+C(high[i],high[j]))/(6*nt);
                out[36+z]+=(C(low[i],high[j])+C(low[j],high[i]))/(12*nt);
            }
        }
    }
    return out;
}
}
int main(int argc,char** argv) {
    if(argc!=7) throw std::invalid_argument("tag frames warm stride seed nt");
    int tag=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),nt=std::stoi(argv[6]);
    if(nt<4 || tag<0 || frames<1 || warm<0 || stride<1) throw std::invalid_argument("schedule");
    uint64_t seed=std::stoull(argv[5]);
    Random rng(seed+1000000007ULL*side+1000003ULL*tag);
    boundary::Lattice box(side,nt,true);
    auto f=box.initialize(rng,tag%2);
    BridgeScores b(nt);
    for(int i=0;i<warm;++i)box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j){
        for(int i=0;i<stride;++i)box.sweep(f,beta,rng);
        if(nt==24)std::cout.write(reinterpret_cast<const char*>(f.data()),f.size()*sizeof(Q));
        auto r=measure(f,b,box);
        std::cout.write(reinterpret_cast<const char*>(r.data()),sizeof(r));
    }
}
