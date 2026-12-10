// Gauge-invariant interpolation between two ten-step tori and one twenty-step torus.
#define main original_purity_sampler_main
#include "../slabs/heatbath.cpp"
#undef main
#include <numeric>
#include <type_traits>

namespace sewn {
using Field=std::vector<Q>;
using Plaquette=std::array<int,4>;
struct Staple { int a,b,c,group,center_plane; };
struct Incident { std::array<Staple,8> paths{};int size=0; };
void install(Field& f,int e,const Q& q){f[e]=q;f[e^1]=inverse(q);}
double value(const Field& f,const Plaquette& p){
    return dot(mul(f[p[0]],f[p[1]]),mul(f[p[3]^1],f[p[2]^1]));
}

class Box {
    int l,n,v,sites;
    std::array<std::vector<Plaquette>,3> faces;
    std::array<std::vector<Plaquette>,12> seam_planes;
    std::vector<Incident> table;
    int site(int s,int t,int x)const {return (s*n+t)*v+x;}
    static int link(int a,int dir){return 2*(4*a+dir);}
    int extra(int s,int x)const{return 2*(4*sites+s*v+x);}
    int move(int x,int dir)const {
        int a=dir==1?1:dir==2?l:l*l;
        return x+a*((x/a)%l==l-1?1-l:1);
    }
    void add(int g,Plaquette p,int center_plane=-1) {
        faces[g].push_back(p);
        if(center_plane>=0)seam_planes[center_plane].push_back(p);
        for(int j=0;j<4;++j) {
            auto& k=table[p[j]/2];
            if(k.size==8)throw std::logic_error("wrong face degree");
            int a=p[(j+1)%4],b=p[(j+2)%4],c=p[(j+3)%4];
            k.paths[k.size++]=(p[j]&1)?Staple{a,b,c,g,center_plane}:Staple{c^1,b^1,a^1,g,center_plane};
        }
    }
    double sum(const Field& f,int g)const {
        double result=0.;for(const auto& p:faces[g])result+=value(f,p);
        return result;
    }
public:
    Box(int space,int time):l(space),n(time),v(l*l*l),sites(2*n*v),table(4*sites+2*v) {
        if(l<2||n<2)throw std::invalid_argument("both periodic directions need at least two sites");
        for(int s=0;s<2;++s)for(int t=0;t<n;++t)for(int x=0;x<v;++x) {
            int at=site(s,t,x);
            for(int i=1;i<4;++i)for(int j=i+1;j<4;++j)
                add(0,{link(at,i),link(site(s,t,move(x,i)),j),link(site(s,t,move(x,j)),i)^1,link(at,j)^1});
            for(int i=1;i<4;++i) {
                const int next=move(x,i);
                const bool on_plane=t==n-1 && next<x;
                const int plane=3*s+i-1;
                add(t==n-1?1:0,{link(at,0),link(site(s,(t+1)%n,x),i),link(site(s,t,next),0)^1,link(at,i)^1},
                    on_plane?plane:-1);
                if(t==n-1)
                    add(2,{extra(s,x),link(site(1-s,0,x),i),extra(s,next)^1,link(at,i)^1},on_plane?6+plane:-1);
            }
        }
        if(faces[1].size()!=size_t(6*v) || faces[2].size()!=size_t(6*v) ||
           faces[0].size()!=size_t(6*sites-6*v))throw std::logic_error("plaquette counts");
    }
    int nfaces()const{return 6*sites;}
    int spatial_side()const{return l;}
    int time_steps()const{return n;}
    size_t degrees()const{return table.size();}
    std::array<double,12> center_sums(const Field& f)const{
        std::array<double,12> sums{};
        for(size_t plane=0;plane<sums.size();++plane)
            for(const auto& p:seam_planes[plane])sums[plane]+=value(f,p);
        return sums;
    }
    Field initial(Random& rng,bool hot)const{
        Field f(2*table.size());for(int e=0;e<int(f.size());e+=2)install(f,e,hot?rng.haar():identity);return f;
    }
    double action(const Field& f,double lambda)const{return sum(f,0)+(1-lambda)*sum(f,1)+lambda*sum(f,2);}
    double score(const Field& f,double beta)const{return beta*(sum(f,2)-sum(f,1));}
    template<class Weight> Q weighted_local(const Field& f,int e,Weight weight)const{
        Q result{};const auto& item=table[e];
        for(int j=0;j<item.size;++j) {
            const auto& p=item.paths[j];const auto q=mul(mul(f[p.a],f[p.b]),f[p.c]);
            const double coeff=weight(p);
            for(int t=0;t<4;++t)result[t]+=coeff*q[t];
        }
        return result;
    }
    Q local(const Field& f,int e,const std::array<double,3>& w)const{
        return weighted_local(f,e,[&](const Staple& p){return w[p.group];});
    }
    void sweep(Field& f,Random& rng,double beta,double lambda)const {
        std::array<double,3>w{1.,1-lambda,lambda};
        for(int e=0;e<int(table.size());++e) {
            auto s=local(f,e,w);double r=std::sqrt(dot(s,s));
            if(r>0.) {
                for(auto& c:s)c/=r;
                install(f,2*e,mul(s,rng.central(beta*r)));
            }else install(f,2*e,rng.haar());
        }
    }
    // An independent ordinary geometry. Crossed sheet indices give exactly the
    // 2n-periodic coordinates t+s*n. Direct sheet indices close at period n.
    template<class Visitor>void ordinary_faces(bool crossed,Visitor visit)const {
        auto index=[&](int sheet,int t,int x,int mu) {
            if(crossed && mu==0 && t==n-1)return extra(sheet,x);
            return link(site(sheet,t,x),mu);
        };
        for(int t=0;t<2*n;++t)for(int x=0;x<v;++x)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j) {
            auto head=[&](int dir) {
                if(dir) return std::array<int,2>{t,move(x,dir)};
                return std::array<int,2>{crossed?(t+1)%(2*n):(t/n)*n+(t+1)%n,x};
            };
            auto a=head(i),b=head(j);
            Plaquette p{index(t/n,t%n,x,i),index(a[0]/n,a[0]%n,a[1],j),
                        index(b[0]/n,b[0]%n,b[1],i)^1,index(t/n,t%n,x,j)^1};
            if constexpr(std::is_invocable_v<Visitor,Plaquette,int,int,int,int>)visit(p,t,x,i,j);
            else visit(p);
        }
    }
    void check(Random& rng)const {
        auto f=initial(rng,true),fresh=initial(rng,true),gauge=f;
        std::vector<Q> g(sites);for(auto& q:g)q=rng.haar();
        for(int s=0;s<2;++s)for(int t=0;t<n;++t)for(int x=0;x<v;++x){
            int a=site(s,t,x);for(int mu=0;mu<4;++mu){
                int b=mu?site(s,t,move(x,mu)):site(s,(t+1)%n,x);
                int e=link(a,mu);install(gauge,e,mul(mul(g[a],f[e]),inverse(g[b])));
            }
            if(t==n-1){
                int e=extra(s,x);install(gauge,e,mul(mul(g[a],f[e]),inverse(g[site(1-s,0,x)])));
            }
        }
        const double lam=.371;std::array<double,3>w{1.,1-lam,lam};std::vector<double> delta(table.size());
        double endpoint_err=0.;
        for(bool cross:{false,true}) {
            double total=0.;
            ordinary_faces(cross,[&](const Plaquette& p) {
                double old=value(f,p);total+=old;
                for(int j:p){int e=j&~1;auto original=f[e];install(f,e,fresh[e]);
                    delta[e/2]+=(cross?lam:1-lam)*(value(f,p)-old);install(f,e,original);}
            });
            endpoint_err=std::max(endpoint_err,std::abs(total-action(f,double(cross))));
        }
        double staple_err=0.;
        for(size_t e=0;e<table.size();++e) {
            auto s=local(f,e,w);
            staple_err=std::max(staple_err,std::abs(delta[e]-dot(s,fresh[2*e])+dot(s,f[2*e])));
        }
        double gauge_err=std::max(std::abs(action(f,lam)-action(gauge,lam)),std::abs(score(f,1)-score(gauge,1)));
        double slope=std::abs(action(f,1)-action(f,0)-score(f,1));
        double inactive=0.;
        for(int s=0;s<2;++s)for(int x=0;x<v;++x){
            auto free_cross=local(f,extra(s,x)/2,{1,1,0});
            auto free_direct=local(f,link(site(s,n-1,x),0)/2,{1,0,1});
            inactive=std::max({inactive,dot(free_cross,free_cross),dot(free_direct,free_direct)});
        }
        std::cout<<"L "<<l<<" T "<<n<<" degrees "<<table.size()<<" endpoint "<<endpoint_err
                 <<" every link "<<staple_err<<" gauge "<<gauge_err<<" slope "<<slope<<" unused Haar field "<<inactive<<"\n";
        if(std::max({endpoint_err,staple_err,gauge_err,slope,inactive})>2e-9)throw std::logic_error("invalid sewn geometry");
    }
};
}
#ifndef YM_SEWN_NO_MAIN
int main(int argc,char** argv){
    using namespace sewn;
    if(argc==4 && std::string(argv[1])=="--check"){
        Random rng(7853457);
        Box(std::stoi(argv[2]),std::stoi(argv[3])).check(rng);
        return 0;
    }
    if(argc==2 && std::string(argv[1])=="--check"){
        Random rng(235911351);
        for(auto [l,n]:{std::pair{2,3},std::pair{6,10}})Box(l,n).check(rng);
        return 0;
    }
    if(argc!=7 && argc!=10)return 2;
    int windows=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    auto seed=std::stoull(argv[5]);bool hot=std::stoi(argv[6]);
    int space=argc==10?std::stoi(argv[7]):6, period=argc==10?std::stoi(argv[8]):10;
    double beta=argc==10?std::stod(argv[9]):2.510363;
    if(windows<3||warm<0||count<=0||stride<=0||count%stride)return 2;
    Box box(space,period);Random rng(seed);std::vector<Field> replicas;std::vector<int> labels(windows),a(windows-1),k(windows-1);
    for(int j=0;j<windows;++j)replicas.push_back(box.initial(rng,hot));
    std::iota(labels.begin(),labels.end(),0);std::vector<double> score(windows);
    std::cout<<std::setprecision(12)<<"# L "<<space<<" T "<<period<<" beta "<<beta<<" K "<<windows<<" warm "<<warm
             <<" measured "<<count<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<" sewn 1\n";
    std::cout<<"# sweep scores endpoint_plaquettes endpoint_walker_ids\n";
    for(int sw=1;sw<=warm+count;++sw){
        for(int j=0;j<windows;++j){
            box.sweep(replicas[j],rng,beta,double(j)/(windows-1));
            score[j]=box.score(replicas[j],beta);
        }
        for(int j=sw%2;j<windows-1;j+=2){
            if(sw>warm)++k[j];
            if(std::log(rng.uniform())<(score[j]-score[j+1])/(windows-1)){
                replicas[j].swap(replicas[j+1]);std::swap(score[j],score[j+1]);std::swap(labels[j],labels[j+1]);
                if(sw>warm)++a[j];
            }
        }
        if(sw>warm&&(sw-warm)%stride==0){
            std::cout<<sw-warm;for(auto x:score)std::cout<<" "<<x;
            std::cout<<" "<<box.action(replicas.front(),0)/box.nfaces()<<" "<<box.action(replicas.back(),1)/box.nfaces()
                     <<" "<<labels.front()<<" "<<labels.back()<<"\n";
        }
    }
    std::cout<<"# swaps";for(int j=0;j<windows-1;++j)std::cout<<" "<<a[j]<<"/"<<k[j];std::cout<<"\n";
}
#endif
