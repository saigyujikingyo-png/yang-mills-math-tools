// Five spatially aligned center fields and their complete center-link gradients.
#define YM_BAND_CURRENT_LIBRARY
#include "mixed_band_current.cpp"

namespace dictionary {
using band::Vec;
using slice::Fields;
constexpr int L=6,N=6,V=216,K=5,TR=15;
constexpr int QQ=4*K,M=QQ+TR,D=M+TR,FQ=D+TR,EARLY=FQ+K*K,COLS=EARLY+2;
constexpr double beta=2.510363;
constexpr std::array<int,K> lap={12,18,24,24,64};
using Row=std::array<double,COLS>;
using Five=std::array<double,K>;
using Weight=std::array<double,3*V>;
int tri(int i,int j){return i*(2*K-i+1)/2+j-i;}
int mod(int x,int n){return slice::mod(x,n);}
int xy(int x,int y){return mod(x,3)+3*mod(y,3);}
int shift(int a,int mu,int d) {
    int stride=mu==1?1:mu==2?L:L*L;
    int x=a/stride%L;return a+(mod(x+d,L)-x)*stride;
}
int edge(int a,int mu){return 2*(4*a+mu);}
int flat(int e){return 3*(e/4%V)+e%4-1;}
struct Ring{band::Face path;std::array<int,8> e{};};
struct Differential{double value;std::array<Vec,8> grad;};
struct Group{std::array<int,9> kernel;int weight=0,sign=0,mark=0;};
struct Config{std::vector<std::array<Differential,4>> loops;std::vector<double> ref,low;std::vector<band::Forces> force;};
struct State{Five q{},f{},short_arm{};std::array<std::array<Vec,K>,3*V> v{};double h=0.;};

class Geometry {
    const int seam;
    band::Observer legacy;
    std::array<std::array<int,2>,3> planes={{{1,2},{1,3},{2,3}}};
    std::vector<std::array<Ring,4>> rings;
    std::vector<Group> groups;
    std::array<std::array<int,9>,V> shifts{};
    std::array<std::array<double,4>,V> wave{};
    int total=0;
    Ring make_ring(int at,int mu,int nu,int a,int b) const {
        Ring r;int x=at;
        for(int z=0;z<4;++z)for(int j=0;j<(z%2?b:a);++j) {
            int dir=z%2?nu:mu,sgn=z<2?1:-1,n=shift(x,dir,sgn);
            int e=edge(sgn>0?x:n,dir)+(sgn<0);r.e[r.path.size]=flat(e/2);
            r.path.edge[r.path.size++]=e;x=n;
        }
        if(x!=at)throw std::runtime_error("open loop");return r;
    }
    static double trace(const Ring& r,const Fields& f) {
        Q s=identity;for(int j=0;j<r.path.size;++j)s=mul(s,f[r.path.edge[j]]);return s[0];
    }
    Weight signed_reference(const std::vector<double>& ref,int origin,const Group& g,int cross) const {
        Weight out{};
        for(int j=0;j<9;++j)if(g.kernel[j]){
            int d=xy(j%3-cross*(seam>=1),j/3-cross*(seam==2));
            for(int r=0;r<V;++r)for(int p=0;p<3;++p)
                out[3*r+p]+=g.kernel[j]*ref[3*(origin*V+shifts[r][d])+p]/(3.*V);
        }
        return out;
    }
public:
    explicit Geometry(int kind):seam(kind),legacy(L,N,2,kind),rings(3*N*V) {
        for(int x=0;x<V;++x) {
            for(int j=0;j<9;++j)shifts[x][j]=shift(shift(x,1,2*(j%3)),2,2*(j/3));
            double a=2*std::acos(-1.)*(x%L)/L,b=2*std::acos(-1.)*(x/L%L)/L;
            wave[x]={std::cos(a+b),std::sin(a+b),std::cos(a-b),std::sin(a-b)};
        }
        for(int x=0;x<N*V;++x)for(int p=0;p<3;++p) {
            int mu=planes[p][0],nu=planes[p][1];auto& t=rings[3*x+p];
            t={make_ring(x,mu,nu,1,1),make_ring(x,mu,nu,2,1),make_ring(x,mu,nu,1,2),make_ring(x,mu,nu,2,2)};
        }
        for(int a=0;a<4;++a)for(int b=0;b<4;++b)for(int sw=0;sw<2;++sw)for(int sx:{-1,1})for(int sy:{-1,1}) {
            auto turn=[=](int x,int y){return sw?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y};};
            auto ds=turn(b%2-a%2,b/2-a/2);if(ds[0]!=(seam>=1)||ds[1]!=(seam==2))continue;
            std::array<int,9> kern{};
            for(int j=0;j<4;++j){auto u=turn(j%2-a%2,j/2-a/2);kern[xy(u[0],u[1])]+=j==0||j==3?1:-1;}
            int sign=*std::find_if(kern.begin(),kern.end(),[](int x){return x!=0;});
            for(auto& k:kern)k*=sign;
            auto it=std::find_if(groups.begin(),groups.end(),[&](const Group& g){return g.kernel==kern;});
            if(it==groups.end()){groups.push_back({kern});it=groups.end()-1;}
            it->weight++;it->sign+=sign;it->mark+=sign*((a==0||a==3?1:-1)-(b==0||b==3?1:-1));total++;
        }
        if(total!=(32>>seam))throw std::runtime_error("corner multiplicity");
    }
    Config prepare(const Fields& f,const Fields& ape) const {
        Config data;data.force=legacy.force(f);
        data.loops.resize(rings.size());data.ref.resize(rings.size());data.low.resize(rings.size());
        std::array<std::array<std::array<double,4>,3>,N> modes{};
        for(size_t a=0;a<rings.size();++a) {
            for(int j=0;j<4;++j) {
                auto& d=data.loops[a][j];
                d.value=band::evaluate(rings[a][j].path,f,[&](int,const Vec& v,int pos){d.grad[pos]=v;});
            }
            double w=data.ref[a]=trace(rings[a][3],ape);
            int x=a/3;for(int j=0;j<4;++j)modes[x/V][a%3][j]+=w*wave[x%V][j]*(2./V);
        }
        for(size_t a=0;a<rings.size();++a){int x=a/3;for(int j=0;j<4;++j)data.low[a]+=modes[x/V][a%3][j]*wave[x%V][j];}
        return data;
    }
    State state(const Config& cfg,int o,const Group& group) const {
        State s;int iC=o+3,mid=mod(iC,N);
        auto full=signed_reference(cfg.ref,o,group,iC/N),low=signed_reference(cfg.low,o,group,iC/N);
        for(int j:{-2,2}) {
            auto endpoint=signed_reference(cfg.ref,o,group,(iC+j)/N);
            for(int a=0;a<3*V;++a)s.h+=(j<0?1.:-1.)*endpoint[a]*cfg.ref[3*V*mod(iC+j,N)+a];
        }
        for(int x=0;x<V;++x)for(int p=0;p<3;++p){
            int a=3*(mid*V+x)+p,k=3*x+p;
            int m=shift(x,planes[p][0],-1),n=shift(x,planes[p][1],-1);
            double w=full[k],wm=full[3*m+p],wn=full[3*n+p],
                   wmn=full[3*shift(m,planes[p][1],-1)+p];
            std::array<double,4> ws={.25*(w+wm+wn+wmn),.25*(w+wn),.25*(w+wm),w};
            for(int r=0;r<4;++r) {
                const auto& d=cfg.loops[a][r];const auto& ring=rings[a][r];
                int j=r==0?0:r==3?2:1;s.q[j]+=ws[r]*d.value;
                for(int z=0;z<ring.path.size;++z)band::add(s.v[ring.e[z]][j],d.grad[z],ws[r]);
                if(r==3) {
                    s.q[3]+=low[k]*d.value;s.q[4]+=w*(4*d.value*d.value-1)/3.;
                    double adj=w*8*d.value/3.;
                    for(int z=0;z<ring.path.size;++z){auto& u=s.v[ring.e[z]];
                        band::add(u[3],d.grad[z],low[k]);band::add(u[4],d.grad[z],adj);}
                }
            }
        }
        for(int i=0;i<K;++i)s.f[i]=lap[i]*s.q[i];
        for(int x=0;x<V;++x)for(int mu=1;mu<4;++mu){
            const auto& fx=cfg.force[4*(mid*V+x)+mu];Vec all=band::total(fx),diff=fx.before;band::add(diff,fx.after,-1.);
            for(int i=0;i<K;++i){const auto& g=s.v[3*x+mu-1][i];
                s.f[i]-=beta*band::inner(g,all);s.short_arm[i]+=.5*beta*band::inner(g,diff);}
        }
        return s;
    }
    Row measure(const Config& cfg) const {
        Row row{};
        for(int o=0;o<N;++o)for(const auto& g:groups) {
            auto a=state(cfg,o,g);double w=g.weight,sign=g.sign,mk=g.mark;
            for(int i=0;i<K;++i){
                row[i]+=sign*a.q[i];row[K+i]+=sign*a.f[i];row[2*K+i]+=mk*a.short_arm[i];
                row[3*K+i]+=w*a.short_arm[i]*a.h;
                for(int j=0;j<K;++j)row[FQ+i*K+j]+=w*a.f[i]*a.q[j];
                for(int j=i;j<K;++j){
                    int k=tri(i,j);row[QQ+k]+=w*a.q[i]*a.q[j];row[D+k]+=w*a.f[i]*a.f[j];
                    double gram=0;for(const auto& v:a.v)gram+=band::inner(v[i],v[j]);row[M+k]+=w*gram;
                }
            }
            row[EARLY]+=mk*a.h;row[EARLY+1]+=w*a.h*a.h;
        }
        for(auto& z:row)z/=N*total;return row;
    }
    void check(Random& rng,const slice::Box& box) const {
        auto f=box.initial(rng,true);smeared::SpatialAPE sm(L,N);
        auto af=sm.apply(f,4);auto cfg=prepare(f,af);auto actual=measure(cfg);auto old=legacy.measure(f,af,beta);
        auto eq=[](double a,double b,double tol){if(std::abs(a-b)>tol)throw std::runtime_error("dictionary geometry/force mismatch");};
        eq(actual[2*K+2],old[0],2e-12);eq(actual[K+2],old[1],2e-12);
        eq(actual[D+tri(2,2)],old[3],2e-12);eq(actual[3*K+2],old[14],2e-12);
        eq(actual[EARLY],old[12],2e-12);eq(actual[EARLY+1],old[13],2e-12);
        const auto& group=groups.front();int origin=3,mid=0;auto base=state(cfg,origin,group);
        Vec dir{.6,-.4,.8};
        for(int mu=1;mu<4;++mu){int x=17*mu+2,e=edge(mid*V+x,mu);
            auto displaced=[&](double h){Fields d=f;double l=std::sqrt(band::inner(dir,dir));
                slice::put(d,e,mul({std::cos(l*h),dir[0]*std::sin(l*h)/l,dir[1]*std::sin(l*h)/l,dir[2]*std::sin(l*h)/l},f[e]));
                return state(prepare(d,af),origin,group).q;};
            double h=1e-4;auto u=displaced(h),v=displaced(-h);
            for(int j=0;j<K;++j)eq((u[j]-v[j])/(2*h),band::inner(dir,base.v[3*x+mu-1][j]),3e-9);
        }
        for(int r=0;r<4;++r){
            const auto& ring=rings[3*31][r];double w=trace(ring,f),h=.001,sum=0,adj=0;
            for(int k=0;k<ring.path.size;++k)for(int ab=1;ab<4;++ab){
                int e=ring.path.edge[k]&~1;Q rot{std::cos(h),0,0,0};rot[ab]=std::sin(h);
                Fields u=f;slice::put(u,e,mul(rot,f[e]));double up=trace(ring,u);
                slice::put(u,e,mul(inverse(rot),f[e]));double dn=trace(ring,u);
                sum+=(2*w-up-dn)/(h*h);adj+=(4./3)*(2*w*w-up*up-dn*dn)/(h*h);
            }
            eq(sum,3*ring.path.size*w,8e-6);eq(adj,8*ring.path.size*(4*w*w-1)/3.,4e-5);
        }
        std::vector<Q> g(V*N);for(auto& q:g)q=rng.haar();Fields trans=f,gauged=f;
        auto up=[&](int x){return x/V+1<N?x+V:shift(shift(x%V,1,2*(seam>=1)),2,2*(seam==2));};
        for(int x=0;x<V*N;++x)for(int mu=0;mu<4;++mu){
            int y=mu?shift(x,mu,1):up(x),e=edge(x,mu);
            slice::put(gauged,e,mul(g[x],mul(f[e],inverse(g[y]))));slice::put(trans,e,f[edge(up(x),mu)]);
        }
        for(const auto* d:{&gauged,&trans}){auto other=measure(prepare(*d,sm.apply(*d,4)));
            for(int i=0;i<COLS;++i)eq(actual[i],other[i],3e-12);}
    }
};
}
int main(int argc,char** argv) {
    using namespace dictionary;
    if(argc==2&&std::string(argv[1])=="--check"){Random rng(7314421552);
        for(int c=0;c<3;++c)Geometry(c).check(rng,slice::Box(6,6,2,c));
        std::cout<<"Five center fields, all three seams: old short arms, early endpoints, signed orbit, link gradients, fundamental/adjoint Laplacians, gauge and time translation passed.\n";return 0;}
    if(argc!=7)return 2;int c=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),block=std::stoi(argv[5]);auto seed=std::stoull(argv[6]);
    if(c<0||c>2||warm<0||count<=0||stride<=0||block<=0||count%(stride*block))return 2;
    slice::Box box(L,N,2,c);Geometry obs(c);smeared::SpatialAPE sm(L,N);Random rng(seed);auto f=box.initial(rng,seed%2);Row sum{};
    std::cout<<std::setprecision(14)<<"# L 6 N 6 beta 2.510363 seam "<<c<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<'\n';
    for(int i=1;i<=warm+count;++i){box.sweep(f,beta,rng);int t=i-warm;if(t<=0||t%stride)continue;
        auto row=obs.measure(obs.prepare(f,sm.apply(f,4)));for(int j=0;j<COLS;++j)sum[j]+=row[j];
        if(t%(stride*block))continue;std::cout<<t;for(auto& z:sum){std::cout<<' '<<z/block;z=0.;}std::cout<<'\n';}
    return 0;
}
