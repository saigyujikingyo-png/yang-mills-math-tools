#include <cmath>
#include <vector>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <stdexcept>

namespace ranks {
using namespace cut;
constexpr int N=6, mid=3;
using Labels=std::array<int,N>;
struct Stats {
    Labels keys{};
    std::array<double,N> mean{},prod{};
    std::array<double,10> obs{};
};
Stats stats(const Frame& f){
    Stats s;
    std::array<std::array<double,v>,N> O{};
    for(int t=0;t<N;t++){
        for(int k=0;k<3;k++){
            double mean=0;
            for(int i=0;i<v;i++){
                Q u=identity;
                int j=i;
                for(int h=0;h<6;h++){u=mul(u,link(f,t,j,k+1));j=step(j,k);}
                mean+=u[0];
            }
            if(mean==0)throw std::runtime_error("zero sign");
            if(mean<0)s.keys[t]|=1<<k;
            if(std::abs(mean/v)>=.16)s.keys[t]|=1<<(k+3);
        }
        for(int i=0;i<v;i++){
            auto p=[&](int k){
                return dot(mul(link(f,t,i,k+1),link(f,t,step(i,k),3)),
                           mul(link(f,t,i,3),link(f,t,step(i,2),k+1)));
            };
            O[t][i]=(p(0)-p(1))*.5;
            s.mean[t]+=O[t][i]/v;
        }
    }
    for(int t=0;t<N;t++)for(int i=0;i<v;i++)
        s.prod[t]+=O[(t+2)%N][i]*O[(t+4)%N][i]/v;
    #include "local.inc"
    return s;
}
Frame translate(Frame f,int mask){
    for(int t=0;t<N;t++)for(int i=0;i<v;i++)for(int k=0;k<3;k++){
        if((mask&(1<<k)) && step(i,k)<i){
            for(double& z:f[4*(t*v+i)+1+k])z=-z;
        }
    }
    return f;
}
void one(const Frame& f,const Frame& h,double& raw,double& tree,double& err){
    Frame a=f,b=h;
    for(int i=0;i<v;i++)for(int k=1;k<=3;k++)
        std::swap(a[4*(mid*v+i)+k],b[4*(mid*v+i)+k]);
    auto half=[&](const Frame& u,const Frame& w,bool fit){
        auto c=arc(u,N,0,mid,w,0,mid,fit);
        auto d=arc(u,N,mid,0,w,mid,0,fit);
        err=std::max({err,c.error,d.error});
        if(fit)err=std::max({err,c.tree_diff,d.tree_diff});
        return c.diff+d.diff;
    };
    raw=half(f,a,false)+half(h,b,false);
    tree=half(f,a,true)+half(h,b,true);
    double full=beta*((total(a,N)-total(f,N))+(total(b,N)-total(h,N)));
    if(std::abs(full-raw)>1.e-9)throw std::runtime_error("failed full-action check");
}
void record(const Frame& f,const Frame& g,int pair,int frame){
    auto a=stats(f),b=stats(g);
    std::cout<<pair<<','<<frame;
    for(const Stats& s:{a,b}){
        for(int q:s.keys)std::cout<<','<<q;
        for(double z:s.mean)std::cout<<','<<z;
        for(double z:s.prod)std::cout<<','<<z;
    }
    auto F=translate(f,a.keys[0]&7);
    double error=0;
    for(int i=0;i<8;i++){
        auto G=translate(g,(b.keys[0]&7)^i);
        if(i==0 && ((stats(F).keys[0]&7)!=0 || (stats(G).keys[0]&7)!=0))
            throw std::runtime_error("center transport");
        double raw,tree;
        one(F,G,raw,tree,error);
        std::cout<<','<<raw<<','<<tree;
    }
    std::cout<<','<<error;
    for(const Stats& s:{a,b})for(double z:s.obs)std::cout<<','<<z;
    std::cout<<'\n';
}
}
