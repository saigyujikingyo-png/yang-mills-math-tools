#define main previous_slab_entry
#include "../../../../slabs/heatbath.cpp"
#undef main
#include <iomanip>

namespace cut {
constexpr int v=216;
constexpr double beta=2.510363;
using Frame=std::vector<Q>;
using Gauge=std::array<Q,v>;
int step(int i,int k){
    int h=(k==0?1:k==1?6:36);
    return i+(i/h%6==5?-5*h:h);
}
const Q& link(const Frame& f,int t,int i,int k){
    return f.at(4*(t*v+i)+k);
}
Gauge fix(const Frame& f,int t){
    Gauge g{};
    g[0]=identity;
    for(int i=1;i<v;i++){
        int k=i%6?0:(i/6)%6?1:2;
        int p=i-(k==0?1:k==1?6:36);
        g[i]=normalized(mul(g[p],link(f,t,p,k+1)));
    }
    return g;
}
Gauge align(const Frame& f,int t,const Frame& q,int z,bool do_tree){
    auto a=fix(f,t),b=fix(q,z);
    Gauge g{};
    for(int i=0;i<v;i++)g[i]=do_tree?normalized(mul(inverse(a[i]),b[i])):identity;
    return g;
}
double total(const Frame& f,int n){
    double val=0;
    for(int t=0;t<n;t++)for(int i=0;i<v;i++)for(int k=0;k<3;k++){
        int j=step(i,k);
        val+=dot(mul(link(f,t,i,0),link(f,(t+1)%n,i,k+1)),
                 mul(link(f,t,i,k+1),link(f,t,j,0)));
    }
    return val;
}
struct ArcResult { double diff,tree_diff,error; };
ArcResult arc(const Frame& f,int n,int from,int to,const Frame& other,
              int p,int q,bool do_tree){
    auto a=align(f,from,other,p,do_tree),b=align(f,to,other,q,do_tree);
    int last=(to+n-1)%n;
    if(last==from)throw std::logic_error("arc needs at least two steps");
    double delta=0,tree_diff=0,err=0;
    for(int i=0;i<v;i++)for(int k=0;k<3;k++){
        int j=step(i,k);
        Q A=mul(mul(a[i],link(other,p,i,k+1)),inverse(a[j]));
        Q B=mul(mul(b[i],link(other,q,i,k+1)),inverse(b[j]));
        const auto& U=link(f,from,i,k+1);
        const auto& W=link(f,to,i,k+1);
        const auto& g=link(f,from,i,0);
        const auto& h=link(f,from,j,0);
        const auto& l=link(f,last,i,0);
        const auto& r=link(f,last,j,0);
        const auto& V=link(f,(from+1)%n,i,k+1);
        const auto& Y=link(f,last,i,k+1);
        double before=dot(mul(g,V),mul(U,h))+dot(mul(l,W),mul(Y,r));
        double after=dot(mul(g,V),mul(A,h))+dot(mul(l,B),mul(Y,r));
        double alt=dot(mul(mul(inverse(a[i]),g),V),
                       mul(link(other,p,i,k+1),mul(inverse(a[j]),h)))+
                   dot(mul(mul(l,b[i]),link(other,q,i,k+1)),mul(Y,mul(r,b[j])));
        err=std::max(err,std::abs(after-alt));
        delta+=after-before;
        if((k==0&&i%6!=5)||(k==1&&i%6==0&&i/6%6!=5)||(k==2&&i%36==0&&i/36!=5))
            tree_diff+=std::abs(after-before);
    }
    return {beta*delta,tree_diff,err};
}
void record(const Frame& x,int nx,const Frame& y,int ny,int trial){
    int sx=2,sy=4;
    double maxerr=0,treeloss=0;
    std::cout<<trial;
    for(bool tree:{false,true}){
        auto a=arc(x,nx,0,sx,y,0,sy,tree);
        auto b=arc(y,ny,0,sy,x,0,sx,tree);
        auto c=arc(x,nx,sx,0,y,sy,0,tree);
        auto d=arc(y,ny,sy,0,x,sx,0,tree);
        std::cout<<','<<a.diff+b.diff<<','<<c.diff+d.diff;
        for(auto z:{a,b,c,d}){
            maxerr=std::max(maxerr,z.error);
            if(tree)treeloss+=z.tree_diff;
        }
    }
    Frame X=x,Y=y;
    for(int i=0;i<v;i++)for(int k=1;k<=3;k++){
        std::swap(X[4*i+k],Y[4*i+k]);
        std::swap(X[4*(sx*v+i)+k],Y[4*(sy*v+i)+k]);
    }
    double whole=beta*((total(X,nx)-total(x,nx))+(total(Y,ny)-total(y,ny)));
    std::cout<<','<<whole<<','<<maxerr<<','<<treeloss<<'\n';
}
}
