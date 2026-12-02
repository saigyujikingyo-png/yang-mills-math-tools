#define YM_WINDING_PROBE_NO_MAIN
#include "mixed_paired_winding_seam_probe.cpp"
#include <map>

namespace curvature {
using namespace probe;
using Edge=std::pair<int,int>;
using Groups=std::map<Edge,std::vector<Plaquette>>;
int component(int x){return (L/2)*(x/(L*L))+((x%L+x/L%L)%L)/2;}

class Quotient {
    int n;
    std::array<Groups,2> groups;
public:
    explicit Quotient(int period):n(period){
        sewn::Box graph(L,n);
        graph.ordinary_faces(false,[&](Plaquette p,int t,int x,int i,int j){
            if(t>=n||i!=0||(t+1)%6!=0)return;
            int y=shifted(x,j);
            int a=component(x),b=component(y);
            if((a==b)!=(sign(x)==sign(y)))throw std::runtime_error("component mask mismatch");
            if(a!=b)groups[((t+1)%n)/6][std::minmax(a,b)].push_back(p);
        });
        for(int i=0;i<n/6;++i){
            if(groups[i].size()!=L*L)throw std::runtime_error("quotient bond count");
            for(const auto& entry:groups[i])if(entry.second.size()!=2*L)
                throw std::runtime_error("parallel bond count");
        }
    }
    std::array<double,4> read(const Field& f) const{
        std::array<double,4> result{};
        for(int s=0;s<n/6;++s)for(const auto& entry:groups[s]){
            double h=0;
            for(const auto& p:entry.second)h+=sewn::value(f,p);
            result[s]+=h;result[2+s]+=h*h;
        }
        return result;
    }
    void check(const Field& f,Random& rng)const{
        auto a=f;
        std::array<std::array<int,L*L/2>,2> eps{};
        for(auto& row:eps)for(auto& x:row)x=rng.uniform()<.5?-1:1;
        for(int s=0;s<n/6;++s)for(int x=0;x<V;++x)if(eps[s][component(x)]<0){
            int t=(s*6+n-1)%n,e=2*4*(t*V+x);Q q=a[e];for(double& y:q)y=-y;
            sewn::install(a,e,q);
        }
        double max_error=0;
        for(int s=0;s<n/6;++s)for(const auto& entry:groups[s]){
            auto [i,j]=entry.first;int signprod=eps[s][i]*eps[s][j];
            for(const auto& p:entry.second)
                max_error=std::max(max_error,std::abs(sewn::value(a,p)-signprod*sewn::value(f,p)));
        }
        auto p=read(a),q=read(f);
        if(max_error!=0||p[2]!=q[2]||p[3]!=q[3])throw std::logic_error("independent seam-center action");
        std::cout<<"period "<<n<<" bonds "<<groups[0].size()<<" multiplicity "<<2*L
                 <<" signed-face error "<<max_error<<"\n";
    }
};
void run(int n,int id){
    if(id<0||id>=12)throw std::invalid_argument("chain 0..11");
    Random rng(6350911079183ULL+411527*n+347929*id);
    Box box(n,0);Quotient graph(n);auto f=box.initial(rng,id%2);
    for(int i=0;i<(id<6?256:512);++i)box.sweep(f,rng);
    std::cout<<std::setprecision(16)<<"period,chain,record,raw0,raw6,orbit2_0,orbit2_6\n";
    for(int j=0;j<192;++j){
        for(int i=0;i<4;++i)box.sweep(f,rng);
        auto out=graph.read(f);
        std::cout<<n<<','<<id<<','<<j;
        for(auto x:out)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){
        Random rng(637773777);
        for(int n:{6,12}){curvature::Quotient q(n);probe::Box b(n,0);q.check(b.initial(rng,true),rng);}
    }else if(argc==3)curvature::run(std::stoi(argv[1]),std::stoi(argv[2]));
    else throw std::invalid_argument("check or n chain");
}
