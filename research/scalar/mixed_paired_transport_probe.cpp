// Replay the Wilson circle. Only observable construction differs from the archived runs.
#define main original_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main

namespace transport {
constexpr int L=12,T=6,V=L*L*L;
constexpr double beta=2.299188;
struct Reading {double f=0, term=0, div=0, ward=0;};
int step(int s,int d,int sign) {
    int stride=d==0?V:(d==1?1:(d==2?L:L*L)), size=d==0?T:L;
    return s+(((s/stride)%size+sign+size)%size-(s/stride)%size)*stride;
}
Q bridge(const std::vector<Q>& u,int s,int d,int p,bool up) {
    if(up)return mul(mul(u[4*s+p],u[4*step(s,p,1)+d]),inverse(u[4*step(s,d,1)+p]));
    int behind=step(s,p,-1);
    return mul(mul(inverse(u[4*behind+p]),u[4*behind+d]),u[4*step(behind,d,1)+p]);
}
Q magnetic(const std::vector<Q>& u,int s,int d) {
    Q h{};
    for(int p=1;p<4;++p)if(p!=d)for(bool up:{false,true}){
        auto w=bridge(u,s,d,p,up);
        for(int j=0;j<4;++j)h[j]+=w[j];
    }
    return h;
}
Q projected(Q h,const Q& u) {
    double a=dot(h,u);
    for(int j=0;j<4;++j)h[j]-=a*u[j];
    return h;
}
Reading measure(const std::vector<Q>& u,int t,bool with_outer=false) {
    double electricTwice=0,magneticFour=0,inner=0,ward=0;
    for(int a=0;a<2;++a)for(int x=0;x<V;++x)for(int d=1;d<=3;++d){
        int s=(t+a)%T*V+x;
        const auto& q=u[4*s+d];
        auto hm=magnetic(u,s,d), he=bridge(u,s,d,0,a==0);
        double qm=dot(q,hm), qe=dot(q,he);
        magneticFour+=qm;
        electricTwice+=qe;
        inner+=dot(hm,he)+.5*dot(hm,hm)-qm*(qe+.5*qm);
        if(with_outer){
            const auto other=bridge(u,s,d,0,a!=0);
            ward+=.5*(dot(hm,he)-dot(hm,other)-qm*(qe-dot(q,other)));
        }
    }
    return {(.5*electricTwice+.125*magneticFour)/(6*V)-.60,
            inner/(6*V),-(1.5/beta)*magneticFour/(6*V),ward/(6*V)};
}

double face(const std::vector<Q>& u,int s,int d,int p){
    return dot(mul(u[4*s+d],u[4*step(s,d,1)+p]),
               mul(u[4*s+p],u[4*step(s,p,1)+d]));
}
std::pair<double,double> independent(const std::vector<Q>& u,int t) {
    double mag=0,el=0;
    for(int x=0;x<V;++x)for(int d=1;d<=3;++d){
        int s=t*V+x;
        el+=face(u,s,0,d);
        for(int p=d+1;p<=3;++p)mag+=face(u,s,d,p)+face(u,step(s,0,1),d,p);
    }
    return {mag,el+.5*mag};
}
void verify(){
    Random rng(7990117);
    Slab box(L,T,0,rng,true,true);
    auto u=box.snapshot(),v=u;
    const int t=5;
    auto base=measure(u,t,true);
    auto [B,S]=independent(u,t);
    if(std::abs(base.f+.60-S/(6*V))>2e-13 ||
       std::abs(base.div+6*B/(beta*6*V))>2e-13)throw std::runtime_error("normalization");
    double eps=2e-5;
    for(int sign:{-1,1}){
        for(int a=0;a<2;++a)for(int x=0;x<V;++x)for(int d=1;d<=3;++d){
            int s=(t+a)%T*V+x,e=4*s+d;
            auto force=projected(magnetic(u,s,d),u[e]);
            double len=std::sqrt(dot(force,force));
            for(int j=0;j<4;++j)v[e][j]=u[e][j]*std::cos(eps*len)+
                (len?sign*std::sin(eps*len)*force[j]/len:0);
        }
        auto res=independent(v,t);
        if(sign==-1)S=res.second;
        else if(std::abs((res.second-S)/(2*eps*6*V)-base.term)>1e-7)
            throw std::runtime_error("directional derivative");
    }
    std::vector<Q> gauges(T*V);
    for(auto& g:gauges)g=rng.haar();
    for(int s=0;s<T*V;++s)for(int d=0;d<4;++d)
        v[4*s+d]=mul(mul(gauges[s],u[4*s+d]),inverse(gauges[step(s,d,1)]));
    auto chk=[&](Reading r){
        if(std::max({std::abs(base.f-r.f),std::abs(base.div-r.div),
                     std::abs(base.term-r.term),std::abs(base.ward-r.ward)})>2e-12)
            throw std::runtime_error("gauge or reflected force");
    };
    chk(measure(v,t,true));
    for(int a=0;a<T;++a)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
        int s=a*V+x, orig=(2*T-a-(d==0))%T*V+x;
        v[4*s+d]=d==0?inverse(u[4*orig+d]):u[4*orig+d];
    }
    chk(measure(v,(T-1-t+T)%T,true));
    std::cout<<"cell action, divergence normalization, directional derivative, gauge and reflection verified\n";
}
void sample(int chain,bool with_outer){
    Random outer(202611291483ULL+92473*chain),inner(745126892903ULL+139939*chain);
    Slab box(L,T,0,outer,chain%2,true);
    for(int i=0;i<192;++i)box.sweep(beta,outer);
    std::cout<<std::setprecision(16)<<"chain,draw,offset,inner,f0,q0,d0,f1,q1,d1"
             <<(with_outer?",w0,w1,adj0,adj1\n":"\n");
    for(int d=0;d<64;++d){
        for(int j=0;j<3;++j)box.sweep(beta,outer);
        int o=(chain+d)%3;
        for(int it=0;it<8;++it){
            if(it)box.sweep(beta,inner,o,3);
            auto u=box.snapshot();
            auto a=measure(u,(o+1)%T,with_outer),b=measure(u,(o+4)%T,with_outer);
            std::cout<<chain<<','<<d<<','<<o<<','<<it<<','<<a.f<<','<<a.term<<','<<a.div
                     <<','<<b.f<<','<<b.term<<','<<b.div;
            if(with_outer){
                std::cout<<','<<a.ward<<','<<b.ward;
                for(int center:{(o+1)%T,(o+4)%T}) {
                    double adjacent=independent(u,(center+T-1)%T).second+
                                    independent(u,(center+1)%T).second;
                    std::cout<<','<<adjacent/(12*V)-.60;
                }
            }
            std::cout<<'\n';
        }
    }
}
}
int main(int argc,char** argv){
    if(argc<2 || argc>3 || (argc==3&&std::string(argv[2])!="--ward"))
        throw std::invalid_argument("check or chain number [--ward]");
    if(std::string(argv[1])=="check")transport::verify();
    else transport::sample(std::stoi(argv[1]),argc==3);
}
