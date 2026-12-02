// Conditional arms initialized from the original four-dimensional periodic Wilson sample.
#define main shared_wilson_main
#include "../slabs/heatbath.cpp"
#undef main
#include <memory>

namespace {
constexpr int L=6, T=24, V=L*L*L;
constexpr double beta=2.299188;
int time_at(int t) { return (t%T+T)%T; }
int index(int t,int x,int mu) { return 4*(time_at(t)*V+x)+mu; }

struct Geometry {
    std::vector<std::array<std::array<int,3>,6>> paths;
    std::array<std::array<int,3>,V> next;
    Geometry() : paths(4*T*V) {
        std::vector<int> counts(paths.size());
        for (int x=0;x<V;++x) for (int i=0;i<3;++i) {
            int stride=i==0 ? 1 : (i==1 ? L : L*L);
            next[x][i]=x+((x/stride)%L==L-1 ? 1-L : 1)*stride;
        }
        for (int t=0;t<T;++t) for (int x=0;x<V;++x)
            for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
                auto lab=[](int t0,int site,int mu) { return index(t0,site,mu)+1; };
                Loop p={lab(t,x,i),lab(t+(i==0),i==0 ? x : next[x][i-1],j),
                        -lab(t,next[x][j-1],i),-lab(t,x,j)};
                for (int q=0;q<4;++q) {
                    int id=std::abs(p[q])-1, a=p[(q+1)%4], b=p[(q+2)%4], c=p[(q+3)%4];
                    paths[id][counts[id]++]=p[q]>0 ? std::array<int,3>{-c,-b,-a} : std::array<int,3>{a,b,c};
                }
            }
        for (int n:counts) if (n!=6) throw std::runtime_error("incorrect plaquette incidence");
    }
    Q read(const std::vector<Q>& field,int e) const {
        const auto& x=field[std::abs(e)-1];
        return e>0 ? x : inverse(x);
    }
    double square(const std::vector<Q>& field,int time) const {
        std::array<std::array<Q,3>,V> smooth, lines;
        for (int x=0;x<V;++x) for (int i=0;i<3;++i) {
            int n=index(time,x,i+1);
            Q h=field[n];
            for (double& v:h) v*=4.;
            for (const auto& p:paths[n]) if ((std::abs(p[0])-1)%4!=0) {
                Q s=mul(mul(read(field,p[0]),read(field,p[1])),read(field,p[2]));
                for (int a=0;a<4;++a) h[a]+=s[a];
            }
            smooth[x][i]=dot(h,h)>1.e-26 ? normalized(h) : field[n];
        }
        for (int x=0;x<V;++x) for (int i=0;i<3;++i)
            lines[x][i]=mul(smooth[x][i],smooth[next[x][i]][i]);
        double sum=0;
        for (int x=0;x<V;++x) for (int i=0;i<3;++i) for (int j=i+1;j<3;++j)
            sum+=dot(mul(lines[x][i],lines[next[next[x][i]][i]][j]),
                     mul(lines[x][j],lines[next[next[x][j]][j]][i]));
        return sum/(3*V);
    }
};

struct Arm {
    const Geometry& g;
    std::vector<Q> state;
    std::vector<int> active;
    Arm(const Geometry& geometry,const std::vector<Q>& original,int left,int right)
        : g(geometry),state(original) {
        const int length=time_at(right-left);
        for (int i=0;i<4*T*V;++i) {
            int distance=time_at(i/(4*V)-left);
            if (distance<length && (i%4==0 || distance>0)) active.push_back(i);
        }
    }
    void update(int id,Random& r) {
        Q h{};
        for (const auto& p:g.paths[id]) {
            Q s=mul(mul(g.read(state,p[0]),g.read(state,p[1])),g.read(state,p[2]));
            for (int i=0;i<4;++i) h[i]+=s[i];
        }
        double length=std::sqrt(dot(h,h));
        if (length<1.e-14) {state[id]=r.haar(); return;}
        for (double& x:h) x/=length;
        state[id]=mul(h,r.central(beta*length));
    }
    void forward(Random& r) { for (int id:active) update(id,r); }
    void backward(Random& r) {
        for (auto i=active.rbegin();i!=active.rend();++i) update(*i,r);
    }
};

void verify(const Geometry& geometry) {
    Random init(371); Slab lattice(L,T,0.,init,true,true);
    auto before=lattice.snapshot();
    auto expected=lattice.matched_slices(2);
    for (int t=0;t<T;++t)
        if (std::abs(expected[t][1]-geometry.square(before,t))>2.e-15)
            throw std::runtime_error("different square");
    Arm positive(geometry,before,0,12), negative(geometry,before,12,0);
    Random shared(471), own(471);
    lattice.sweep(beta,shared,0,12);
    positive.forward(own); negative.forward(own);
    const auto after=lattice.snapshot();
    for (int i=0;i<4*T*V;++i) {
        auto result=i/(4*V)<12 ? positive.state[i] : negative.state[i];
        if (result!=after[i]) throw std::runtime_error("conditional sweep differs from shared Wilson kernel");
    }
    for (int o=0;o<T;++o) for (int q=0;q<=2;++q) for (int dir:{-1,1}) {
        const int start=o+dir*2*q, end=o+12;
        Arm trial(geometry,before,dir==1 ? start : end,dir==1 ? end : start);
        if (trial.active.size()!=static_cast<std::size_t>(V*(4*(12-2*q)-3)))
            throw std::runtime_error("wrong arm boundary");
    }
    std::cout<<"Every square, both complete update arms and all translated arm sizes verified\n";
}

void sample(const Geometry& g,int chain,bool hot,const std::array<std::uint64_t,7>& seeds,
            int burn,int blocks,int draws) {
    Random outer(seeds[0]); Slab lattice(L,T,0.,outer,hot,true);
    std::array<std::unique_ptr<Random>,6> rng;
    for (int k=0;k<6;++k) rng[k]=std::make_unique<Random>(seeds[k+1]);
    for (int k=0;k<burn;++k) lattice.sweep(beta,outer);
    std::cout<<std::setprecision(16)<<"chain,start,block,draw,offset,seed_outer";
    for (int t=0;t<T;++t) std::cout<<",w"<<t;
    for (auto name:{"a","c","d"}) for (auto side:{"p","m"})
        for (int k=0;k<4;++k) std::cout<<','<<name<<side<<k;
    std::cout<<'\n';
    constexpr std::array<int,3> cycles={48,160,16};
    for (int n=0;n<blocks*draws;++n) {
        for (int j=0;j<12;++j) lattice.sweep(beta,outer);
        auto original=lattice.snapshot();
        auto measured=lattice.matched_slices(2);
        int o=(5*n+chain)%24, end=o+12;
        std::cout<<chain<<','<<(hot ? "hot":"cold")<<','<<n/draws<<','<<n%draws<<','<<o<<','<<seeds[0];
        for (const auto& s:measured) std::cout<<','<<s[1];
        for (int q=0;q<3;++q) for (int side=0;side<2;++side) {
            int dir=1-2*side, boundary=o+dir*2*q;
            Arm arm(g,original,dir==1 ? boundary:end,dir==1 ? end:boundary);
            Random& r=*rng[2*q+side];
            std::array<double,4> averages{};
            for (int k=0;k<cycles[q];++k) {
                arm.forward(r); arm.backward(r);
                if (k%2==1) {
                    const double near=q==2 ? measured[time_at(o+4*dir)][1] : g.square(arm.state,o+4*dir);
                    averages[4*k/cycles[q]]+=(g.square(arm.state,o+6*dir)-near)/(cycles[q]/8);
                }
            }
            for (double a:averages) std::cout<<','<<a;
        }
        std::cout<<'\n';
        if ((n+1)%draws==0) std::cout<<std::flush;
    }
}
}
int main(int argc,char** argv) {
    try {
        Geometry geometry;
        if (argc==2 && std::string(argv[1])=="--self-test") {verify(geometry); return 0;}
        if (argc!=13) throw std::invalid_argument("chain hot|cold seven_seeds burn blocks draws");
        std::array<std::uint64_t,7> seeds;
        for (int k=0;k<7;++k) seeds[k]=std::stoull(argv[3+k]);
        sample(geometry,std::stoi(argv[1]),std::string(argv[2])=="hot",seeds,
               std::stoi(argv[10]),std::stoi(argv[11]),std::stoi(argv[12]));
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
}
