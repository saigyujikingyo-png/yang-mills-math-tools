// Three existing Wilson gradients. All control moves act on private copies.
#include "gradient-measure.hpp"

namespace transported {
using Four = std::array<Poly,4>;
using Out = std::array<double,42>;
using Matrix = std::array<double,666>;
using Link = std::array<Q,2>;
constexpr int depth=4;
double drift=0, norm_error=0, reverse_error=0;
int parity(int s) { return (s%side + (s/side)%side + (s/(side*side))%side)&1; }
Q mean(const Q& h){
    const double z2 = beta*beta*dot(h,h);
    double r=0;
    for(int j=40;j>=2;--j)r=1/(2*j+z2*r);
    Q y=h;
    for(auto& a:y)a*=beta*r;
    return y;
}
Q move(const Q& q,const Q& H,const Q& L,const Q& R,bool undo) {
    double hh=dot(H,H);
    Q A=L,B=R;
    if(hh>0) {
        const double a=(dot(L,H)-dot(R,H))/hh;
        for(int j=0;j<4;++j){
            double D=L[j]-R[j]-a*H[j];
            A[j]=(H[j]+D)*.5;
            B[j]=(H[j]-D)*.5;
        }
        // Normalizing both separately avoids scaling drift close to H=0.
        A=normalized(A); B=normalized(B);
    }
    Q u=undo ? mul(mul(A,inverse(q)),B) : mul(mul(B,inverse(q)),A);
    return u;
}
void step(Field& f, const BridgeScores& b,const boundary::Lattice& box,
          int t,int sign,bool undo,bool test){
    for(int i=0;i<3*volume;++i) {
        int j=undo ? 3*volume-1-i : i;
        const int s=t*volume+j/3, mu=j%3+1;
        auto& q=f[4*s+mu];
        auto H=box.edge_staple(f,4*s+mu);
        auto L=b.staple(f,s,mu,0,sign<0),R=b.staple(f,s,mu,0,sign>0);
        auto u=move(q,H,L,R,undo);
        if(test){
            drift=std::max(drift,std::abs(dot(q,H)-dot(u,H)));
            norm_error=std::max(norm_error,std::abs(1.-dot(u,u)));
        }
        q=u;
    }
}

void gram(Out& out,int offset,const Poly& x,const Poly& y,double w){
    for(int i=0;i<3;++i) for(int j=i;j<3;++j)
        out[offset++]+=w*(x[i]*y[j]+y[i]*x[j])*.5;
}
Poly minus(const Poly& x,const Poly& y){
    return {x[0]-y[0],x[1]-y[1],x[2]-y[2]};
}
void arm(const Field& original,const BridgeScores& b,const boundary::Lattice& box,
         int origin,int sign,Out& out,Matrix& wide,bool test) {
    const int nt=b.nt;
    const double denom=3.*nt/depth;
    Field f=original;
    std::vector<Q> means(volume);
    for(int t=origin;t<nt;t+=depth){
        Four raw[3]{}, mix[3]{};
        std::array<std::array<double,36>,3> rows{};
        int bond=sign>0?t:b.wrap(t-1);
        for(int i=0;i<depth;++i) {
            if(i) for(int k=1;k<depth;++k)step(f,b,box,b.wrap(t+k*sign),sign,false,test);
            for(int p=0;p<volume;++p)
                means[p]=mean(box.edge_staple(f,4*(bond*volume+p)));
            for(int a=0;a<3;++a) {
                Poly e{},o{};
                for(const auto &tan:b.slices[t][a]){
                    int s=tan.s,mu=tan.mu;
                    int l=bond*volume+s%volume,r=b.plus[l][mu];
                    auto q=f[4*b.wrap(t+sign)*volume+4*(s%volume)+mu];
                    auto force=[&](const Q& x,const Q& y){
                        return sign>0?mul(mul(x,q),inverse(y)):mul(mul(inverse(x),q),y);
                    };
                    auto w=force(f[4*l],f[4*r]);
                    auto w0=force(means[l%volume],f[4*r]), w1=force(f[4*l],means[r%volume]);
                    if(parity(l))std::swap(w0,w1);
                    for(int z=0;z<3;++z) {
                        raw[a][i][z]+=dot(tan.gradient[z],w);
                        e[z]+=dot(tan.gradient[z],w0);
                        o[z]+=dot(tan.gradient[z],w1);
                    }
                }
                for(int z=0;z<3;++z) {
                    mix[a][i][z]=.5*(e[z]+o[z]);
                    rows[a][9*i+z]=raw[a][i][z];
                    rows[a][9*i+3+z]=e[z];
                    rows[a][9*i+6+z]=o[z];
                }
                if(i==0){
                    auto dif=minus(e,o);
                    gram(out,0,dif,dif,.25/denom);
                    auto tr=minus(raw[a][i],mix[a][i]);
                    gram(out,30,tr,tr,1./denom);
                }
            }
        }
        for(int a=0;a<3;++a){
            int col=0;
            for(int i=0;i<36;++i)for(int j=i;j<36;++j)
                wide[col++]+=rows[a][i]*rows[a][j]/denom;
            for(int i=0;i<depth;++i)for(int j=i+1;j<depth;++j){
                auto dr=minus(raw[a][i],raw[a][j]);
                auto dm=minus(mix[a][i],mix[a][j]);
                gram(out,6,dr,dr,1./(depth*depth*denom));
                gram(out,12,dm,dm,1./(depth*depth*denom));
                gram(out,18,dr,dm,1./(depth*depth*denom));
                if(i==0 && j==1)gram(out,24,dm,dm,.25/denom);
            }
            Poly delta{};
            for(int i=0;i<depth;++i)for(int z=0;z<3;++z)
                delta[z]+=(raw[a][i][z]-mix[a][i][z])/depth;
            gram(out,36,delta,delta,1./denom);
        }
        if(test){
            for(int i=depth-1;i>0;--i)for(int k=depth-1;k>0;--k)
                step(f,b,box,b.wrap(t+k*sign),sign,true,true);
        }
    }
    if(test)for(size_t i=0;i<f.size();++i)for(int k=0;k<4;++k)
         reverse_error=std::max(reverse_error,std::abs(f[i][k]-original[i][k]));
}
}
int main(int argc,char**argv) {
    if(argc!=7)throw std::invalid_argument("tag frames warm stride seed nt");
    int tag=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),nt=std::stoi(argv[6]);
    if(nt<16||nt%8||frames<1||stride<1||warm<0)throw std::invalid_argument("schedule");
    uint64_t seed=std::stoull(argv[5]);
    Random rng(seed+1000000007ULL*side+1000003ULL*tag);
    boundary::Lattice box(side,nt,true);
    auto f=box.initialize(rng,tag%2);
    BridgeScores b(nt);
    for(int i=0;i<warm;++i)box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j){
        for(int i=0;i<stride;++i)box.sweep(f,beta,rng);
        const bool test=nt==24;
        if(test)std::cout.write(reinterpret_cast<const char*>(f.data()),f.size()*sizeof(Q));
        auto old=measure(f,b,box);
        transported::Out r{};
        int origin=(tag+j)%transported::depth;
        std::array<transported::Matrix,2> wide{};
        for(int sign:{1,-1})transported::arm(f,b,box,origin,sign,r,wide[sign<0],test);
        std::cout.write(reinterpret_cast<const char*>(old.data()),sizeof(old));
        std::cout.write(reinterpret_cast<const char*>(r.data()),sizeof(r));
        std::cout.write(reinterpret_cast<const char*>(wide.data()),sizeof(wide));
        if(test){
            const double errs[3]={transported::drift,transported::norm_error,transported::reverse_error};
            std::cout.write(reinterpret_cast<const char*>(errs),sizeof(errs));
        }
    }
}
