// Ordinary or true two-free-end SU(2) Wilson geometry, with full magnetic slice weights.
#define main underlying_wilson_heatbath
#include "../slabs/heatbath.cpp"
#undef main
#include <chrono>

namespace boundary {
using Field=std::vector<Q>;
struct Neighbor {std::array<int,4> plus,minus;};
class Lattice {
    int l,n,v;
    bool closed;
    std::vector<Neighbor> site;
    int length(int d)const{return d==0?n:l;}
    int stride(int d)const{return d==0?v:(d==1?1:(d==2?l:l*l));}
    static Q times_inverse(const Q& a,const Q& b){return mul(a,inverse(b));}
    Q staple(const Field& f,int s,int mu,int& degree)const{
        Q h{}; int u=site[s].plus[mu];degree=0;
        for(int nu=0;nu<4;++nu)if(nu!=mu){
            int p=site[s].plus[nu],b=site[s].minus[nu];
            if(p>=0){
                Q q=times_inverse(mul(f[4*s+nu],f[4*p+mu]),f[4*u+nu]);
                for(int i=0;i<4;++i)h[i]+=q[i];
                ++degree;
            }
            if(b>=0){
                Q q=mul(mul(inverse(f[4*b+nu]),f[4*b+mu]),f[4*site[b].plus[mu]+nu]);
                for(int i=0;i<4;++i)h[i]+=q[i];
                ++degree;
            }
        }
        return h;
    }
    double plaquette(const Field& f,int s,int i,int j)const{
        return dot(mul(f[4*s+i],f[4*site[s].plus[i]+j]),mul(f[4*s+j],f[4*site[s].plus[j]+i]));
    }
public:
    Lattice(int side,int slices,bool periodic):l(side),n(slices),v(l*l*l),closed(periodic),site(n*v){
        for(int s=0;s<n*v;++s)for(int d=0;d<4;++d){
            int a=stride(d),sz=length(d),x=s/a%sz;
            site[s].plus[d]=(!closed&&d==0&&x==sz-1)?-1:s+a*(x==sz-1?1-sz:1);
            site[s].minus[d]=(!closed&&d==0&&x==0)?-1:s+a*(x==0?sz-1:-1);
        }
    }
    Field initialize(Random& rng,bool hot)const{
        Field f(4*n*v,identity);
        if(hot)for(int s=0;s<n*v;++s)for(int d=0;d<4;++d)
            if(site[s].plus[d]>=0)f[4*s+d]=rng.haar();
        return f;
    }
    Q edge_staple(const Field& f,int edge)const {
        int degree;
        return staple(f,edge/4,edge%4,degree);
    }
    void update_edge(Field& f,int edge,double beta,Random& rng)const {
        Q h=edge_staple(f,edge);
        const double k=std::sqrt(dot(h,h));
        if (k==0) f[edge]=rng.haar();
        else {
            for (double& entry:h) entry/=k;
            f[edge]=mul(h,rng.central(beta*k));
        }
    }
    void sweep(Field& f,double beta,Random& rng)const{
        for(int s=0;s<n*v;++s)for(int d=0;d<4;++d)if(site[s].plus[d]>=0)
            update_edge(f,4*s+d,beta,rng);
    }
    std::vector<double> magnetic(const Field& f)const{
        std::vector<double> m(n);
        for(int t=0;t<n;++t){
            for(int x=0;x<v;++x)for(int i=1;i<=3;++i)for(int j=i+1;j<=3;++j)
                m[t]+=plaquette(f,t*v+x,i,j);
            m[t]/=3*v;
        }
        return m;
    }
    void check()const{
        Random rng(249034154);auto f=initialize(rng,true),alt=initialize(rng,true),gauge=f;
        std::vector<double> differences(4*n*v);
        std::vector<Q> g(n*v);for(auto& h:g)h=rng.haar();
        int count=0;double maxcheck=0,mag=0;
        for(int s=0;s<n*v;++s)for(int d=0;d<4;++d)if(site[s].plus[d]>=0)
            gauge[4*s+d]=mul(mul(g[s],f[4*s+d]),inverse(g[site[s].plus[d]]));
        for(int s=0;s<n*v;++s)for(int i=0;i<4;++i)if(site[s].plus[i]>=0)
            for(int j=i+1;j<4;++j){
                double q=plaquette(f,s,i,j);++count;if(i>0)mag+=q;
                maxcheck=std::max(maxcheck,std::abs(q-plaquette(gauge,s,i,j)));
                std::array<int,4> edges{4*s+i,4*site[s].plus[i]+j,4*s+j,4*site[s].plus[j]+i};
                for(int e:edges){Q original=f[e];f[e]=alt[e];differences[e]+=plaquette(f,s,i,j)-q;f[e]=original;}
            }
        for(int s=0;s<n*v;++s)for(int d=0;d<4;++d)if(site[s].plus[d]>=0){
            int deg;auto h=staple(f,s,d,deg);
            int want=(!closed&&d>0&&(s/v==0||s/v==n-1))?5:6;
            if(deg!=want)throw std::logic_error("wrong boundary degree");
            maxcheck=std::max(maxcheck,std::abs(differences[4*s+d]-(dot(h,alt[4*s+d])-dot(h,f[4*s+d]))));
        }
        auto m=magnetic(f);
        for(double avg:m)mag-=3*v*avg;
        if(count!=3*v*(2*n-(!closed))||std::abs(mag)>5e-10||maxcheck>2e-12)
            throw std::logic_error("Wilson geometry audit");
        std::cout<<"periodic "<<closed<<" faces "<<count<<" gauge/staple max "<<maxcheck
                 <<" magnetic sum error "<<mag<<"\n";
    }
};
void work(int m,int n,int id,bool bench){
    if((m!=6&&m!=12)||(n!=m&&n!=2*m)||id<0||id>=12)throw std::invalid_argument("m, slices, chain");
    int l=2*m;double beta=m==6?2.299188:2.510363;
    auto start=std::chrono::steady_clock::now();
    Lattice box(l,n,false);Random rng(9537416801993ULL+605047*m+339431*n+181177*id);
    auto field=box.initialize(rng,id%2);
    if(bench){
        for(int i=0;i<4;++i)box.sweep(field,beta,rng);
        auto sample=box.magnetic(field);
        double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<"L "<<l<<" slices "<<n<<" 4 heatbaths plus one profile "<<sec<<"s mean0 "<<sample.front()<<"\n";
        return;
    }
    int warm=m==6?(id%4<2?384:768):(id%4<2?512:896);
    int records=m==6?192:96;
    std::cout<<std::setprecision(16)<<"chain,phase,sweep";
    for(int t=0;t<n;++t)std::cout<<",M"<<t;
    std::cout<<'\n';
    auto write=[&](int phase,int count){
        std::cout<<id<<','<<phase<<','<<count;
        for(double p:box.magnetic(field))std::cout<<','<<p;
        std::cout<<'\n';
    };
    for(int i=1;i<=warm;++i){box.sweep(field,beta,rng);if(i%64==0)write(0,i);}
    for(int i=1;i<=records;++i){
        for(int k=0;k<4;++k)box.sweep(field,beta,rng);
        write(1,4*i);
    }
}
}
#ifndef YM_FREE_ARC_BOUNDARY_NO_MAIN
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){
        boundary::Lattice(4,6,false).check();boundary::Lattice(4,6,true).check();
    }else if(argc==5)boundary::work(std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),std::string(argv[1])=="bench");
    else throw std::invalid_argument("check or bench/run m slices chain");
}
#endif
