// Free Wilson arcs with both full-weight spatial boundary slices integrated.
#define YM_SEWN_NO_MAIN
#include "mixed_paired_sewn.cpp"

namespace final_star {
using sewn::Field;
using sewn::Plaquette;
constexpr int L=12,N=6,V=L*L*L,J=5;
constexpr double beta=2.299188;
using Path=std::array<int,3>;
struct Incident {std::array<Path,6> paths{};int count=0;};
using Matrix=std::array<double,(J+1)*(J+1)>;

class Arc {
    std::vector<Incident> incident;
    std::vector<Plaquette> faces;
    std::array<std::vector<Plaquette>,2> ends;
    std::vector<int> active;
    std::vector<std::array<int,3>> edge_endpoints;
    void add(const Plaquette& p){
        faces.push_back(p);
        for(int i=0;i<4;++i){
            int a=p[(i+1)%4],b=p[(i+2)%4],c=p[(i+3)%4];
            auto& item=incident[p[i]/2];
            if(item.count==6)throw std::logic_error("unexpected open face incidence");
            item.paths[item.count++]=(p[i]&1)?Path{a,b,c}:Path{c^1,b^1,a^1};
        }
    }
    Q local(const Field& field,int e) const {
        Q sum{};
        const auto& incident_e=incident[e];
        for(int i=0;i<incident_e.count;++i){
            const auto& p=incident_e.paths[i];
            Q q=mul(mul(field[p[0]],field[p[1]]),field[p[2]]);
            for(int j=0;j<4;++j)sum[j]+=q[j];
        }
        return sum;
    }
public:
    Arc():incident(4*N*V){
        // Use one sheet of the independently checked ordinary-periodic face generator.
        sewn::Box box(L,N);
        box.ordinary_faces(false,[&](Plaquette p,int t,int,int i,int){
            if(t>=N||(t==N-1&&i==0))return;
            add(p);
            if(i!=0&&(t==0||t==N-1))ends[t!=0].push_back(p);
        });
        if(faces.size()!=3*(2*N-1)*V||ends[0].size()!=3*V||ends[1].size()!=3*V)
            throw std::logic_error("free arc face counts");
        for(int t=0;t<N;++t)for(int x=0;x<V;++x)for(int mu=0;mu<4;++mu){
            int e=4*(t*V+x)+mu;
            int degree=mu==0?(t==N-1?0:6):((t==0||t==N-1)?5:6);
            if(incident[e].count!=degree)throw std::logic_error("free boundary staple count");
            if(!degree)continue;
            active.push_back(e);
            int stride=(mu==1?1:(mu==2?L:L*L));
            int y=mu? t*V+x+stride*(x/stride%L==L-1?1-L:1):(t+1)*V+x;
            edge_endpoints.push_back({e,t*V+x,y});
        }
    }
    Field initial(Random& rng,bool hot) const {
        Field f(2*incident.size(),identity);
        if(hot)for(int e:active)sewn::install(f,2*e,rng.haar());
        return f;
    }
    void sweep(Field& f,Random& rng) const {
        for(int e:active){
            Q q=local(f,e);
            double norm=std::sqrt(dot(q,q));
            if(norm==0){sewn::install(f,2*e,rng.haar());continue;}
            for(auto& v:q)v/=norm;
            sewn::install(f,2*e,mul(q,rng.central(beta*norm)));
        }
    }
    static std::array<double,J+1> characters(double p){
        std::array<double,J+1> result{1,2*p};
        for(int i=2;i<=J;++i)result[i]=2*p*result[i-1]-result[i-2];
        return result;
    }
    Matrix read(const Field& f) const {
        Matrix m{};
        for(size_t site=0;site<ends[0].size();++site){
            auto x=characters(sewn::value(f,ends[0][site]));
            auto y=characters(sewn::value(f,ends[1][site]));
            for(int i=0;i<=J;++i)for(int j=0;j<=J;++j)m[i*(J+1)+j]+=x[i]*y[j];
        }
        for(auto& v:m)v/=ends[0].size();
        return m;
    }
    void check()const {
        Random rng(40850201977ULL);
        auto f=initial(rng,true),fresh=initial(rng,true),gauge=f;
        std::vector<Q> g(N*V);
        for(auto& q:g)q=rng.haar();
        for(auto edge:edge_endpoints)
            sewn::install(gauge,2*edge[0],mul(mul(g[edge[1]],f[2*edge[0]]),inverse(g[edge[2]])));
        double gauge_error=0,staple_error=0;
        std::vector<double> delta(incident.size());
        for(auto& p:faces){
            double a=sewn::value(f,p);
            gauge_error=std::max(gauge_error,std::abs(a-sewn::value(gauge,p)));
            for(int k:p){
                int e=k&~1;Q old=f[e];sewn::install(f,e,fresh[e]);
                delta[e/2]+=sewn::value(f,p)-a;sewn::install(f,e,old);
            }
        }
        for(int e:active){auto q=local(f,e);
            staple_error=std::max(staple_error,std::abs(delta[e]-(dot(q,fresh[2*e])-dot(q,f[2*e]))));}
        auto a=read(f),b=read(gauge);
        for(size_t i=0;i<a.size();++i)gauge_error=std::max(gauge_error,std::abs(a[i]-b[i]));
        const auto ordered=read(initial(rng,false));
        for(int i=0;i<=J;++i)for(int j=0;j<=J;++j)
            if(ordered[i*(J+1)+j]!=(i+1)*(j+1))throw std::logic_error("characters at identity");
        std::cout<<"open sites "<<N*V<<" active links "<<active.size()<<" faces "<<faces.size()
                 <<" each endpoint "<<ends[0].size()<<" gauge "<<gauge_error<<" staple "<<staple_error<<"\n";
        if(std::max(gauge_error,staple_error)>1e-11)throw std::logic_error("open gauge/staple check");
    }
};
void run(int chain){
    if(chain<0||chain>=24)throw std::invalid_argument("chain 0..23");
    Random rng(8901540021109ULL+267017*chain);
    Arc arc;auto field=arc.initial(rng,chain%2);
    for(int i=0;i<(chain<12?256:512);++i)arc.sweep(field,rng);
    std::cout<<std::setprecision(16)<<"chain,hot,record";
    for(int i=0;i<=J;++i)for(int j=0;j<=J;++j)std::cout<<",m"<<i<<j;
    std::cout<<"\n";
    for(int k=0;k<192;++k){
        for(int i=0;i<4;++i)arc.sweep(field,rng);
        auto data=arc.read(field);
        std::cout<<chain<<','<<chain%2<<','<<k;
        for(double a:data)std::cout<<','<<a;
        std::cout<<'\n';
    }
}
}
int main(int argc,char** argv){
    if(argc!=2)throw std::invalid_argument("check or chain ID");
    if(std::string(argv[1])=="check")final_star::Arc().check();
    else final_star::run(std::stoi(argv[1]));
}
