// Ordinary SU(2) Wilson tori with a tunable checkerboard winding-seam coupling.
#define YM_SEWN_NO_MAIN
#include "mixed_paired_sewn.cpp"

namespace probe {
using sewn::Field;
using sewn::Plaquette;
#ifdef YM_WINDING_PROBE_OBSERVER
extern "C" void winding_observe(const Q* field,int period,int chain,int record);
#endif
constexpr int L=12,V=L*L*L;
constexpr double beta=2.299188;
struct Path {int a,b,c;bool marked;};
using Paths=std::array<Path,6>;
struct Face {Plaquette p; bool marked;};
int shifted(int x,int d){
    int a=d==1?1:(d==2?L:L*L);
    return x+a*(x/a%L==L-1?1-L:1);
}
int sign(int x){return ((x/(L*L)+(x%L+x/L%L)/2)&1)?-1:1;}
int parity(int x){return (x%L+x/L%L+x/(L*L))&1;}

double bessel_a_over_k(double square){
    // I_2(k)/(k I_1(k)) and the removable k=0 value 1/4.
    double x=square*.25,term=1.,den=1.,num=.25;
    for(int j=1;j<=40;++j){
        term*=x/(j*(j+1.));
        den+=term;num+=.5*term/(j+2.);
        if(term<1e-17*den)break;
    }
    return num/den;
}
struct Record {
    std::array<double,2> raw{},rb{},even{},odd{};
    double bulk_raw=0,bulk_rb=0;
};

class Box {
    int n;
    double v;
    std::vector<Paths> incident;
    std::vector<int> degree;
    std::vector<Face> faces;
    std::array<std::vector<Plaquette>,2> switched;
    void add(const Plaquette& p,bool marked){
        faces.push_back({p,marked});
        for(int i=0;i<4;++i){
            int a=p[(i+1)%4],b=p[(i+2)%4],c=p[(i+3)%4];
            auto e=p[i]/2;
            if(degree[e]>=6)throw std::runtime_error("more than six incident faces");
            incident[e][degree[e]++]=(p[i]&1)?Path{a,b,c,marked}:Path{c^1,b^1,a^1,marked};
        }
    }
    Q local(const Field& f,int e,Q* marked=nullptr,Q* all=nullptr) const {
        Q h{};
        for(const auto& p:incident[e]){
            Q a=mul(mul(f[p.a],f[p.b]),f[p.c]);
            double coeff=p.marked?v:beta;
            for(int j=0;j<4;++j){
                h[j]+=coeff*a[j];
                if(p.marked&&marked)(*marked)[j]+=a[j];
                if(all)(*all)[j]+=a[j];
            }
        }
        return h;
    }
    static double sum_faces(const Field& f,const std::vector<Plaquette>& list){
        double a=0;for(const auto& p:list)a+=sewn::value(f,p);return a;
    }
public:
    Box(int n_in,double coupling):n(n_in),v(coupling),incident(4*n*V),degree(4*n*V){
        if(n!=6&&n!=12)throw std::runtime_error("ordinary time must be 6 or 12");
        sewn::Box geometry(L,n);
        geometry.ordinary_faces(false,[&](Plaquette p,int t,int x,int i,int j){
            if(t>=n)return;
            bool seam=i==0&&(t+1)%6==0;
            bool marked=seam&&sign(x)!=sign(shifted(x,j));
            add(p,marked);
            if(marked)switched[((t+1)%n)/6].push_back(p);
        });
        if(faces.size()!=6*n*V||switched[0].size()!=2*V||
           switched[1].size()!=size_t(n==12?2*V:0)||
           !std::all_of(degree.begin(),degree.end(),[](int d){return d==6;}))
            throw std::logic_error("wrong ordinary weighted torus");
    }
    Field initial(Random& rng,bool hot) const {
        Field f(2*incident.size(),identity);
        if(hot)for(int e=0;e<int(incident.size());++e)sewn::install(f,2*e,rng.haar());
        return f;
    }
    void sweep(Field& f,Random& rng)const{
        for(int e=0;e<int(incident.size());++e){
            Q h=local(f,e);
            double k=std::sqrt(dot(h,h));
            if(k==0){sewn::install(f,2*e,rng.haar());continue;}
            for(auto& c:h)c/=k;
            sewn::install(f,2*e,mul(h,rng.central(k)));
        }
    }
    Record read(const Field& f)const{
        Record out;
        for(int s=0;s<n/6;++s)out.raw[s]=sum_faces(f,switched[s]);
        for(int t=0;t<n;++t){
            bool seam=(t+1)%6==0;
            if(!seam&&v!=beta)continue;
            int s=((t+1)%n)/6;
            for(int x=0;x<V;++x){
                int e=4*(t*V+x);
                Q marked{},all{};
                Q h=local(f,e,seam?&marked:nullptr,v==beta?&all:nullptr);
                double response=bessel_a_over_k(dot(h,h));
                if(seam){
                    double val=response*dot(h,marked);
                    (parity(x)?out.odd[s]:out.even[s])+=val;
                }
                if(v==beta){
                    out.bulk_raw+=dot(f[2*e],all)/(3*n);
                    out.bulk_rb+=response*dot(h,all)/(3*n);
                }
            }
        }
        for(int s=0;s<n/6;++s)out.rb[s]=.5*(out.even[s]+out.odd[s]);
        return out;
    }
    void check() const {
        Random rng(5199183+n);auto f=initial(rng,true),gauge=f,flipped=f,fresh=initial(rng,true);
        std::vector<Q> g(n*V);
        for(auto& q:g)q=rng.haar();
        for(int t=0;t<n;++t)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
            int e=4*(t*V+x)+d;
            int y=d?t*V+shifted(x,d):((t+1)%n)*V+x;
            sewn::install(gauge,2*e,mul(mul(g[t*V+x],f[2*e]),inverse(g[y])));
            if(!d&&(t+1)%6==0&&sign(x)<0){
                Q q=f[2*e];for(auto& c:q)c=-c;sewn::install(flipped,2*e,q);
            }
        }
        double ge=0,fe=0,le=0,re=0;
        std::vector<double> delta(incident.size());
        for(const auto& ff:faces){
            const auto& p=ff.p;
            double a=sewn::value(f,p);
            ge=std::max(ge,std::abs(a-sewn::value(gauge,p)));
            fe=std::max(fe,std::abs((ff.marked?-a:a)-sewn::value(flipped,p)));
            for(int j:p){
                int e=j&~1;auto old=f[e];sewn::install(f,e,fresh[e]);
                delta[e/2]+=(ff.marked?v:beta)*(sewn::value(f,p)-a);
                sewn::install(f,e,old);
            }
        }
        for(int e=0;e<int(incident.size());++e){
            auto h=local(f,e);le=std::max(le,std::abs(delta[e]-dot(h,fresh[2*e])+dot(h,f[2*e])));
        }
        auto obs=read(f),obs_g=read(gauge);
        for(int s=0;s<n/6;++s){
            double full=0;
            int t=(6*s+n-1)%n;
            for(int x=0;x<V;++x){int e=4*(t*V+x);Q h{};local(f,e,&h);full+=dot(f[2*e],h)/2;}
            re=std::max({re,std::abs(obs.raw[s]-full),std::abs(obs_g.rb[s]-obs.rb[s])});
        }
        for(double k:{0.01,1.,4.,9.,6*beta})
            if(std::abs(bessel_a_over_k(k*k)*k-std::cyl_bessel_i(2.,k)/std::cyl_bessel_i(1.,k))>3e-14)
                throw std::logic_error("conditional Haar response");
        std::cout<<"n "<<n<<" v "<<v<<" marked/seam "<<switched[0].size()
                 <<" gauge "<<ge<<" sigma "<<fe<<" every link "<<le<<" conditional/raw "<<re<<"\n";
        if(std::max({ge,fe,le,re})>2e-10)throw std::logic_error("Wilson probe check failed");
    }
};

void run(int n,int level,int id){
    if(level<0||level>2||id<0||id>=12)throw std::invalid_argument("level 0..2, chain 0..11");
    Random rng(6350911079183ULL+411527*n+180793*level+347929*id);
    Box box(n,beta*level*.5);auto f=box.initial(rng,id%2);
    for(int i=0;i<(id<6?256:512);++i)box.sweep(f,rng);
    std::cout<<std::setprecision(16)<<"period,level,chain,record,raw0,raw6,rb0,rb6,even0,even6,odd0,odd6,bulk_raw,bulk_rb\n";
    for(int rec=0;rec<192;++rec){
        for(int j=0;j<4;++j)box.sweep(f,rng);
        auto m=box.read(f);
#ifdef YM_WINDING_PROBE_OBSERVER
        winding_observe(f.data(),n,id,rec);
#endif
        std::cout<<n<<','<<level<<','<<id<<','<<rec;
        for(auto a:{m.raw,m.rb,m.even,m.odd})for(double x:a)std::cout<<','<<x;
        std::cout<<','<<m.bulk_raw<<','<<m.bulk_rb<<'\n';
    }
}
}
#ifndef YM_WINDING_PROBE_NO_MAIN
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){
        for(int n:{6,12})for(int l:{0,1,2})probe::Box(n,probe::beta*.5*l).check();
    }else if(argc==4)probe::run(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]));
    else throw std::invalid_argument("check or period level chain");
}
#endif
