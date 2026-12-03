// Retroactive only. Keep all old rows unmodified and re-use precisely the outer fields.
#include "k2-geometry.hpp"
namespace {
using boundary::Field;
using Triple=std::array<double,3>;
using Obs=std::array<double,6>;
struct Geometry{
    int nt;
    std::vector<std::array<int,4>> up,dn;
    Geometry(int n):nt(n),up(n*volume),dn(n*volume) {
        for(int s=0;s<nt*volume;s++)for(int mu=0;mu<4;mu++){
            int k=std::array<int,4>{volume,1,side,side*side}[mu],l=mu?side:nt;
            int c=(s/k)%l;
            up[s][mu]=s+k*(c==l-1?1-l:1);
            dn[s][mu]=s+k*(c==0?l-1:-1);
        }
    }
    Q pin(const Field& f,int s,int k,int i,bool fw) const {
        if(fw)return mul(mul(f[4*s+i],f[4*up[s][i]+k]),inverse(f[4*up[s][k]+i]));
        int q=dn[s][i];
        return mul(mul(inverse(f[4*q+i]),f[4*q+k]),f[4*up[q][k]+i]);
    }
    Obs read(const Field& f)const{
        Obs out{};
        const int n=nt*volume;
        std::vector<std::array<Q,4>> arms(n);
        std::vector<double> rate(n);
        for(int a=0;a<3;a++) {
            const int i=a+1,j=(a+1)%3+1,k=(a+2)%3+1;
            for(int s=0;s<n;s++){
                Q H{};int l=0;
                for(int v:{i,j})for(bool fw:{false,true}) {
                    Q q=pin(f,s,k,v,fw);
                    arms[s][l++]=q;
                    for(int r=0;r<4;r++)H[r]+=q[r];
                }
                rate[s]=.2402907280+.019*std::max(0.,dot(H,H)-1./64-1e-9);
            }
            for(int s=0;s<n;s++){
                int b=up[s][k];
                const auto &u=f[4*s+k],&v=f[4*b+k];
                double h=1-.5*((1-rate[up[s][0]])*(1-rate[up[b][0]])+
                                 (1-rate[dn[s][0]])*(1-rate[dn[b][0]]));
                Q t{},pv{},ptu{};double pp=0;
                for(int l=0;l<4;l++){
                    const auto &x=arms[s][l],&y=arms[b][l];
                    double sign=l<2?1.:-1.;
                    Q w=mul(x,y);
                    double dx=dot(u,x),dy=dot(v,y);
                    for(int r=0;r<4;r++){
                        t[r]+=sign*w[r];pv[r]+=sign*x[r]*dy;ptu[r]+=sign*y[r]*dx;
                    }
                    for(int p=0;p<4;p++) pp+=sign*(p<2?1.:-1.)*dot(x,arms[s][p])*dot(y,arms[b][p]);
                }
                Q rv=mul(t,inverse(v)),rtu=mul(inverse(u),t);
                double r=dot(u,rv),p=dot(u,pv),tt=dot(t,t);
                Triple z{2*tt+r*r,tt-dot(rv,pv)-dot(rtu,ptu)+r*p,pp-dot(pv,pv)-dot(ptu,ptu)+p*p};
                for(int c=0;c<3;c++){
                    out[c]+=4*z[c]/(6*n);
                    out[3+c]+=4*z[c]/(6*n*h);
                }
            }
        }
        return out;
    }
};
}
int main(int argc,char** argv) {
    if(argc!=8)throw std::invalid_argument("index frames warm stride draws outer inner");
    int id=std::stoi(argv[1]),n=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    int period=id<0?32:224;
    Random rng(std::stoull(argv[6])+1000003ULL*(id<0?0:id));
    boundary::Lattice box(side,period,true);
    Geometry geom(period);auto f=box.initialize(rng,id%2!=0);
    for(int i=0;i<warm;i++)box.sweep(f,beta,rng);
    std::cout<<std::setprecision(17);
    for(int j=0;j<n;j++){
        for(int i=0;i<stride;i++)box.sweep(f,beta,rng);
        auto obs=geom.read(f);
        std::cout<<id<<','<<j;
        for(double x:obs)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
