// Paired full four-dimensional Wilson heat baths. Each fixed-Y clone is independent.
#define YM_SPATIAL_FORCE_PROBE_NO_MAIN
#include "mixed_paired_spatial_force_probe.cpp"
#include <chrono>

namespace coupled_probe {
using namespace force_probe;

class PairedBath {
    std::mt19937_64 engine;
    std::normal_distribution<double> normal;
    double uniform(){return std::generate_canonical<double,53>(engine);}
    double haar_cosine(){
        double a=normal(engine),b=normal(engine),c=normal(engine),d=normal(engine);
        return a/std::sqrt(a*a+b*b+c*c+d*d);
    }
    std::array<double,2> cosines(double k0,double k1){
        std::array<double,2> k{k0,k1},c{};std::array<bool,2> have{};
        while(!have[0]||!have[1]){
            bool high=(!have[0]&&k[0]>=1)||(!have[1]&&k[1]>=1);
            bool low=(!have[0]&&k[0]<1)||(!have[1]&&k[1]<1);
            double proposal=0,cut=0,haar=0,low_cut=0;
            if(high){double n=normal(engine);proposal=-std::log1p(-uniform())+.5*n*n;cut=uniform();}
            if(low){haar=haar_cosine();low_cut=uniform();}
            for(int i=0;i<2;++i)if(!have[i]){
                if(k[i]>=1){
                    const double w=proposal/k[i];
                    if(w<2&&cut*cut<1-w/2){c[i]=1-w;have[i]=true;}
                }else if(low_cut<std::exp(k[i]*(haar-1))){c[i]=haar;have[i]=true;}
            }
        }
        return c;
    }
public:
    explicit PairedBath(std::uint64_t seed):engine(seed){}
    std::array<Q,2> draw(Q h0,Q h1,double strength){
        double norm0=std::sqrt(dot(h0,h0)),norm1=std::sqrt(dot(h1,h1));
        auto c=cosines(strength*norm0,strength*norm1);
        if(norm0>0)for(double& v:h0)v/=norm0;else h0=identity;
        if(norm1>0)for(double& v:h1)v/=norm1;else h1=identity;
        double x,y,r;
        do{x=2*uniform()-1;y=2*uniform()-1;r=x*x+y*y;}while(r>=1);
        double t=2*std::sqrt(1-r);
        Q tangent=mul(h0,Q{0,t*x,t*y,1-2*r}),transport=tangent;
        double inner=dot(h0,h1);
        if(inner>-.99999999){
            double a=dot(tangent,h1)/(1+inner);
            for(int j=0;j<4;++j)transport[j]-=a*(h0[j]+h1[j]);
        }else{
            Q direction{};for(int j=0;j<4;++j)direction[j]=h0[j]-h1[j];
            double a=2*dot(tangent,direction)/dot(direction,direction);
            for(int j=0;j<4;++j)transport[j]-=a*direction[j];
        }
        std::array<Q,2> u;double s0=std::sqrt(std::max(0.,1-c[0]*c[0])),s1=std::sqrt(std::max(0.,1-c[1]*c[1]));
        for(int j=0;j<4;++j){u[0][j]=c[0]*h0[j]+s0*tangent[j];u[1][j]=c[1]*h1[j]+s1*transport[j];}
        return u;
    }
};

Field aligned_anchors(Field z){
    for(int x=0;x<2;++x){
        int offset=6*x*volume;std::vector<Q> g(volume);g[0]=identity;
        for(int s=1;s<volume;++s){
            int d=(s%side)?1:((s/side%side)?2:3);
            int stride=d==1?1:d==2?side:side*side;
            g[s]=mul(g[s-stride],z[offset+3*(s-stride)+d-1]);
        }
        for(int s=0;s<volume;++s)for(int d=1;d<=3;++d){
            int idx=offset+3*s+d-1;
            z[idx]=mul(mul(g[s],z[idx]),inverse(g[neighbor(s,d)]));
            if(in_tree(s,d)){
                if(std::abs(z[idx][0]-1)>2e-11||std::hypot(z[idx][1],std::hypot(z[idx][2],z[idx][3]))>2e-12)
                    throw std::logic_error("X tree not aligned");
                z[idx]=identity;
            }
        }
    }
    return z;
}

struct GaugeRefresh {
    std::vector<std::array<int,4>> next;
    std::vector<Q> g,w;
    GaugeRefresh():next(period*volume),g(period*volume),w(period*volume){
        for(int s=0;s<period*volume;++s)for(int d=0;d<4;++d)next[s][d]=neighbor(s,d);
    }
    void operator()(std::array<Field,2>& a,Random& rng){
        for(int t=0;t<period;++t)for(int v=0;v<volume;++v)w[t*volume+v]=(t==1||t==4)?identity:rng.haar();
        for(auto& f:a){
            for(int v=0;v<volume;++v){
                auto time=[&](int t)->const Q&{return f[4*(t*volume+v)];};
                g[volume+v]=identity;g[4*volume+v]=identity;
                g[5*volume+v]=time(4);g[v]=mul(g[5*volume+v],time(5));
                g[3*volume+v]=inverse(time(3));g[2*volume+v]=mul(g[3*volume+v],inverse(time(2)));
            }
            for(int s=0;s<period*volume;++s)g[s]=normalized(mul(w[s],g[s]));
            for(int s=0;s<period*volume;++s)for(int d=0;d<4;++d){
                if(d!=0&&(s/volume==1||s/volume==4))continue;
                f[4*s+d]=mul(mul(g[s],f[4*s+d]),inverse(g[next[s][d]]));
            }
        }
    }
};

void run(int root,const std::string& path,bool bench){
    const Field z=aligned_anchors(load_anchors(path));Reveal r(root);auto active=r.active;
    active.insert(std::lower_bound(active.begin(),active.end(),r.target),r.target);
    boundary::Lattice box(side,period,true);GaugeRefresh refresh;
    std::cout<<std::setprecision(15)<<"root,rank,site,dir,y,clone,step,h00,h01,h02,h03,h10,h11,h12,h13\n";
    for(int y=0;y<(bench?1:2);++y)for(int clone=0;clone<(bench?1:4);++clone){
        std::uint64_t seed=1466152194805197ULL+1047280873ULL*root+70281071ULL*y+8114279ULL*clone;
        Random init(seed+8387),gauge(seed+183631);PairedBath bath(seed+810881);
        auto start=box.initialize(init,clone%2);std::array<Field,2> f{start,std::move(start)};
        for(int x=0;x<2;++x)r.apply(f[x],z,x,y);
        const auto pinned=f;
        const int warm=bench?1:256,records=bench?3:1024;
        for(int t=-warm;t<records;++t){
            for(int e:active){
                auto new_u=bath.draw(box.edge_staple(f[0],e),box.edge_staple(f[1],e),beta);
                f[0][e]=new_u[0];f[1][e]=new_u[1];
            }
            if((t+warm+1)%4==0)refresh(f,gauge);
            if(t>=0){
                std::cout<<root<<','<<r.rank<<','<<r.target/4-4*volume<<','<<r.target%4<<','<<y<<','<<clone<<','<<t;
                for(int x=0;x<2;++x){Q h=box.edge_staple(f[x],r.target);for(double a:h)std::cout<<','<<beta*a;}
                std::cout<<'\n';
            }
        }
        for(int x=0;x<2;++x)for(std::size_t e=0;e<f[x].size();++e)
            if(!std::binary_search(active.begin(),active.end(),int(e))&&pinned[x][e]!=f[x][e])throw std::logic_error("pinned link changed");
    }
}

void check(const std::string& path){
    Field raw=load_anchors(path),z=aligned_anchors(raw);Random rng(65081735);boundary::Lattice box(side,period,true);
    double face_error=0,gauge_error=0,marginal_zmax=0,unit_error=0;
    for(int x=0;x<2;++x)for(int site=0;site<volume;++site)for(int i=1;i<=3;++i)for(int j=i+1;j<=3;++j){
        auto face=[&](const Field& f){int o=6*x*volume;return dot(mul(f[o+3*site+i-1],f[o+3*neighbor(site,i)+j-1]),
            mul(f[o+3*site+j-1],f[o+3*neighbor(site,j)+i-1]));};
        face_error=std::max(face_error,std::abs(face(z)-face(raw)));
    }
    Reveal reveal(0);std::array<Field,2> fields{box.initialize(rng,true),box.initialize(rng,true)};
    std::array<Q,2> old_h;std::array<double,2> old_s;
    for(int i=0;i<2;++i){reveal.apply(fields[i],z,i,0);old_h[i]=box.edge_staple(fields[i],reveal.target);old_s[i]=all_faces(fields[i]);}
    GaugeRefresh ref;ref(fields,rng);
    for(int i=0;i<2;++i){auto h=box.edge_staple(fields[i],reveal.target);
        for(int j=0;j<4;++j)gauge_error=std::max(gauge_error,std::abs(h[j]-old_h[i][j]));
        if(std::abs(all_faces(fields[i])-old_s[i])>2e-9)throw std::logic_error("gauge changed action");
    }
    double tree_error=0;
    for(int t:{2,3,4,5})for(int v=0;v<volume;++v)for(int j=0;j<4;++j)
        tree_error=std::max(tree_error,std::abs(fields[0][4*(t*volume+v)][j]-fields[1][4*(t*volume+v)][j]));
    PairedBath bath(313409173);constexpr int n=100000;
    for(auto ks:std::vector<std::array<double,2>>{{0.,.7},{.4,9.},{2.,13.2},{7.,7.},{3.,6.}}){
        Q a=rng.haar(),b=rng.haar();if(ks[0]==3.)for(int j=0;j<4;++j)b[j]=-a[j];if(ks[0]==7.)b=a;
        std::array<Q,2> src{a,b},h=src;for(int i=0;i<2;++i)for(double& v:h[i])v*=ks[i];
        double sum[2][4]{},squares[2][4]{},second[2]{},fourth[2]{};
        for(int rep=0;rep<n;++rep){auto u=bath.draw(h[0],h[1],1.);
            for(int i=0;i<2;++i){unit_error=std::max(unit_error,std::abs(dot(u[i],u[i])-1));double pr=dot(u[i],src[i]);second[i]+=pr*pr;fourth[i]+=std::pow(pr,4);
                for(int j=0;j<4;++j){sum[i][j]+=u[i][j];squares[i][j]+=u[i][j]*u[i][j];}
            }
            if(ks[0]==7.)for(int j=0;j<4;++j)if(std::abs(u[0][j]-u[1][j])>1e-13)throw std::logic_error("identical pair split");
        }
        for(int i=0;i<2;++i){double k=ks[i],expect=k?std::cyl_bessel_i(2.,k)/std::cyl_bessel_i(1.,k):0;
            for(int j=0;j<4;++j){double mean=sum[i][j]/n,err=std::sqrt((squares[i][j]/n-mean*mean)/n);
                marginal_zmax=std::max(marginal_zmax,std::abs((mean-expect*src[i][j])/err));}
            double sq=second[i]/n,es=k?1-3*expect/k:.25;
            marginal_zmax=std::max(marginal_zmax,std::abs(sq-es)/std::sqrt((fourth[i]/n-sq*sq)/n));
        }
    }
    std::cout<<std::setprecision(12)<<"tree_face "<<face_error<<" refresh_source "<<gauge_error<<" refresh_tree "<<tree_error<<" unit "<<unit_error<<" marginal_max_SE "<<marginal_zmax<<'\n';
    if(face_error>2e-11||gauge_error>1e-12||tree_error>1e-12||unit_error>1e-12||marginal_zmax>6.)throw std::logic_error("paired audit");
}

void cost(int root,const std::string& path){
    const auto raw=load_anchors(path),aligned=aligned_anchors(raw);Reveal r(root);auto active=r.active;
    active.insert(std::lower_bound(active.begin(),active.end(),r.target),r.target);
    boundary::Lattice box(side,period,true);GaugeRefresh ref;
    for(int repeat=0;repeat<2;++repeat)for(int slot=0;slot<2;++slot){
        bool paired=(slot+repeat+root)%2==0;
        std::uint64_t seed=7231194027161ULL+8191*root+714331*repeat;Random init(seed),a(seed+3097),b(seed+10883),g(seed+46091);PairedBath bath(seed+86753);
        std::array<Field,2> f{box.initialize(init,true),box.initialize(init,true)};
        for(int x=0;x<2;++x)r.apply(f[x],paired?aligned:raw,x,0);
        auto tic=std::chrono::steady_clock::now();
        for(int t=0;t<64;++t){
            if(paired){
                for(int e:active){auto v=bath.draw(box.edge_staple(f[0],e),box.edge_staple(f[1],e),beta);f[0][e]=v[0];f[1][e]=v[1];}
                if((t+1)%4==0)ref(f,g);
            }else{
                for(int e:active)box.update_edge(f[0],e,beta,a);
                for(int e:active)box.update_edge(f[1],e,beta,b);
            }
        }
        double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-tic).count();
        std::cout<<root<<','<<repeat<<','<<paired<<','<<seconds<<','<<dot(box.edge_staple(f[0],r.target),box.edge_staple(f[1],r.target))<<'\n';
    }
}
}

int main(int argc,char** argv){
    if(argc==3&&std::string(argv[1])=="check")coupled_probe::check(argv[2]);
    else if(argc==4&&std::string(argv[1])=="cost")coupled_probe::cost(std::stoi(argv[2]),argv[3]);
    else if(argc==4&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"))coupled_probe::run(std::stoi(argv[2]),argv[3],std::string(argv[1])=="bench");
    else throw std::invalid_argument("check root.f64 | run/bench/cost root root.f64");
}
