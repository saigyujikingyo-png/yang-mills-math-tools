// Four open time arcs, paired into 4+8 or 6+6 ordinary SU(2) Wilson circles.
#define main original_wilson_sampler_main
#include "../slabs/heatbath.cpp"
#undef main
#include <memory>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace curvature {
constexpr int times = 12;
using Field = std::vector<Q>;
using Triple = std::array<int,3>;
struct ActionLink {
    std::array<Triple,6> common{};
    int used = 0, old_neighbour = -1, new_neighbour = -1;
};
struct Pair { int from, old_to, new_to; };

class Geometry {
    int L, volume;
    std::vector<ActionLink> links;
    std::vector<std::array<int,4>> common;
    std::vector<Pair> seams;
    std::vector<int> active;

    static bool cut(int t) { return t==1 || t==3 || t==7 || t==11; }
    int edge(int t,int x,int mu) const { return 2*(4*(t*volume+x)+mu); }
    int step(int x,int i) const {
        int s=i==1?1:(i==2?L:L*L);
        return x+s*((x/s)%L==L-1 ? 1-L : 1);
    }
    static void put(Field& u,int e,const Q& q) { u[e]=q;u[e^1]=inverse(q); }
    static int successor(int t,bool rejoined) {
        if(t==1) return rejoined?8:2;
        if(t==3) return rejoined?4:0;
        if(t==7) return rejoined?2:8;
        if(t==11) return rejoined?0:4;
        return t+1;
    }
    void add(std::array<int,4> p) {
        common.push_back(p);
        for(int k=0;k<4;++k) {
            int e=p[k],a=p[(k+1)%4],b=p[(k+2)%4],c=p[(k+3)%4];
            auto& link=links[e/2];
            if(link.used==6) throw std::logic_error("duplicate staple");
            link.common[link.used++]=(e%2)?Triple{a,b,c}:Triple{c^1,b^1,a^1};
        }
    }
    Q staple(const Field& u,int i,double lambda) const {
        const auto& link=links[i];
        Q h{};
        for(int j=0;j<link.used;++j) {
            const auto& p=link.common[j];
            Q value=mul(mul(u[p[0]],u[p[1]]),u[p[2]]);
            for(int c=0;c<4;++c) h[c]+=value[c];
        }
        if(link.old_neighbour>=0) {
            const Q& a=u[link.old_neighbour];
            const Q& b=u[link.new_neighbour];
            for(int c=0;c<4;++c) h[c]+=(1-lambda)*a[c]+lambda*b[c];
        }
        return h;
    }
public:
    explicit Geometry(int side):L(side),volume(side*side*side),links(4*times*volume) {
        if(L<2) throw std::invalid_argument("L>=2 required");
        for(int t=0;t<times;++t) for(int x=0;x<volume;++x) {
            for(int i=1;i<=3;++i) {
                for(int j=i+1;j<=3;++j)
                    add({edge(t,x,i),edge(t,step(x,i),j),edge(t,step(x,j),i)^1,edge(t,x,j)^1});
                if(cut(t)) {
                    int a=edge(t,x,i),b=edge(successor(t,false),x,i),c=edge(successor(t,true),x,i);
                    seams.push_back({a,b,c});
                    links[a/2].old_neighbour=b; links[a/2].new_neighbour=c;
                    links[b/2].old_neighbour=a; links[c/2].new_neighbour=a;
                } else {
                    add({edge(t,x,0),edge(t+1,x,i),edge(t,step(x,i),0)^1,edge(t,x,i)^1});
                }
            }
        }
        for(int i=0;i<int(links.size());++i) {
            int t=i/(4*volume);
            if(i%4==0 && cut(t)) continue;
            const auto& link=links[i];
            if(link.used+(link.old_neighbour>=0)!=6 || (link.old_neighbour<0)!=(link.new_neighbour<0))
                throw std::logic_error("missing interaction");
            active.push_back(i);
        }
        if(int(common.size()+seams.size())!=6*times*volume || int(active.size())!=44*volume)
            throw std::logic_error("face or link count");
    }
    Field make(Random& rng,bool hot,bool full=false) const {
        Field u(2*links.size(),identity);
        if(hot) {
            if(full) {for(int i=0;i<int(links.size());++i) put(u,2*i,rng.haar());}
            else {for(int i:active) put(u,2*i,rng.haar());}
        }
        return u;
    }
    double score(const Field& u,double beta) const {
        double d=0.;
        for(const auto& p:seams) d+=dot(u[p.from],u[p.new_to])-dot(u[p.from],u[p.old_to]);
        return beta*d;
    }
    double action(const Field& u,double lambda) const {
        double s=0.;
        for(const auto& p:common) s+=dot(mul(u[p[0]],u[p[1]]),mul(u[p[3]^1],u[p[2]^1]));
        for(const auto& p:seams) s+=(1-lambda)*dot(u[p.from],u[p.old_to])+lambda*dot(u[p.from],u[p.new_to]);
        return s;
    }
    int faces() const { return 6*times*volume; }
    void sweep(Field& u,Random& rng,double beta,double lambda,bool overrelax=false) const {
        for(int i:active) {
            Q h=staple(u,i,lambda);
            double r=std::sqrt(dot(h,h));
            if(r<1e-14) { if(!overrelax) put(u,2*i,rng.haar()); continue; }
            for(double& v:h) v/=r;
            if(overrelax) {
                double twice=2*dot(h,u[2*i]);
                Q q;
                for(int j=0;j<4;++j) q[j]=twice*h[j]-u[2*i][j];
                put(u,2*i,q);
            } else put(u,2*i,mul(h,rng.central(beta*r)));
        }
    }
    std::vector<int> lengths(bool joined) const {
        std::array<bool,times> visited{};
        std::vector<int> result;
        for(int t=0;t<times;++t) if(!visited[t]) {
            int n=0,p=t;
            do {if(visited[p]) throw std::logic_error("not a cycle");visited[p]=true;++n;p=successor(p,joined);} while(p!=t);
            result.push_back(n);
        }
        std::sort(result.begin(),result.end());
        return result;
    }
    double ordinary(const Field& u,bool joined) const {
        // Independent directed plaquette product on the two ordinary cycles.
        double s=0.;
        for(int t=0;t<times;++t) for(int x=0;x<volume;++x)
            for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
                const int ti=i==0?successor(t,joined):t, xi=i==0?x:step(x,i);
                Q p=mul(u[edge(t,x,i)],u[edge(ti,xi,j)]);
                Q q=mul(u[edge(t,x,j)],u[edge(t,step(x,j),i)]);
                s+=dot(p,q);
            }
        return s;
    }
    Field gauge(const Field& u,const std::vector<Q>& g,bool joined) const {
        Field out=u;
        for(int t=0;t<times;++t) for(int x=0;x<volume;++x) for(int i=0;i<4;++i) {
            int head=i==0?successor(t,joined)*volume+x:t*volume+step(x,i);
            put(out,edge(t,x,i),mul(mul(g[t*volume+x],u[edge(t,x,i)]),inverse(g[head])));
        }
        return out;
    }
    void check(Random& rng) const {
        auto close=[](double a,double b) {
            if(std::abs(a-b)>2e-8) throw std::runtime_error("curvature action check failed");
        };
        if(lengths(false)!=std::vector<int>{4,8} || lengths(true)!=std::vector<int>{6,6})
            throw std::logic_error("time circle lengths");
        Field raw=make(rng,true,true), u=make(rng,true);
        for(bool joined:{false,true}) {
            std::vector<Q> g(times*volume,identity);
            for(int t:{1,3,7,11}) for(int x=0;x<volume;++x) g[t*volume+x]=inverse(raw[edge(t,x,0)]);
            Field fixed=gauge(raw,g,joined);
            close(ordinary(raw,joined),ordinary(fixed,joined));
            close(ordinary(raw,joined),action(fixed,joined?1:0));
            close(ordinary(u,joined),action(u,joined?1:0));
            close(action(fixed,.419),.581*ordinary(raw,false)+.419*ordinary(raw,true));
        }
        std::vector<Q> g(times*volume);
        for(auto& q:g) q=rng.haar();
        for(int x=0;x<volume;++x){
            for(int t:{1,7,8}) g[t*volume+x]=g[2*volume+x];
            for(int t:{3,4,11}) g[t*volume+x]=g[x];
        }
        close(action(u,.421),action(gauge(u,g,false),.421));
        close(score(u,1),action(u,1)-action(u,0));
        close(action(make(rng,false),.37),faces());
        for(int ix=0;ix<int(active.size());ix+=(L<4?1:23)) {
            int i=active[ix];Q old=u[2*i],now=rng.haar(),h=staple(u,i,.367);
            double before=action(u,.367);put(u,2*i,now);
            close(action(u,.367)-before,dot(now,h)-dot(old,h));
        }
        double before=action(u,.52);sweep(u,rng,2.51,.52,true);close(before,action(u,.52));
    }
};
}

int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--check") {
        Random rng(731809);for(int n:{2,3,6})curvature::Geometry(n).check(rng);
        std::cout<<"cycles 4+8 and 6+6, four seam forest, separate and common gauge, local staples, overrelaxation passed\n";return 0;
    }
    if(argc!=10 && argc!=11) {std::cerr<<"L beta windows warmup measured stride seed hot overrelaxation_sweeps [window_threads]\n";return 2;}
    int l=std::stoi(argv[1]),k=std::stoi(argv[3]),warm=std::stoi(argv[4]),measured=std::stoi(argv[5]);
    int stride=std::stoi(argv[6]),hot=std::stoi(argv[8]),over=std::stoi(argv[9]);
    double beta=std::stod(argv[2]); auto seed=std::stoull(argv[7]);
    int threads=argc==11?std::stoi(argv[10]):1;
    if(k<2 || warm<0 || measured<1 || stride<1 || over<0 || beta<0 || threads<1) throw std::invalid_argument("run parameters");
#ifndef _OPENMP
    if(threads>1) throw std::invalid_argument("compile with -fopenmp for parallel windows");
#endif
    Random rng(seed);curvature::Geometry geo(l);
    std::vector<curvature::Field> fields;std::vector<double> scores(k);
    std::vector<int> labels(k),attempt(k-1),accept(k-1);std::iota(labels.begin(),labels.end(),0);
    std::vector<int> last_end(k,-1),crossings(k,0);
    for(int j=0;j<k;++j)fields.push_back(geo.make(rng,hot));
    std::vector<std::unique_ptr<Random>> window_rng;
    if(argc==11) for(int j=0;j<k;++j) {
        // SplitMix64 scrambles distinct window IDs deterministically, independently of scheduling.
        uint64_t state=seed+UINT64_C(0x9e3779b97f4a7c15)*(j+1);
        state=(state^(state>>30))*UINT64_C(0xbf58476d1ce4e5b9);
        state=(state^(state>>27))*UINT64_C(0x94d049bb133111eb);
        window_rng.push_back(std::make_unique<Random>(state^(state>>31)));
    }
    std::cout<<std::setprecision(10)<<"# L "<<l<<" beta "<<beta<<" K "<<k<<" warm "<<warm<<" measured "<<measured
             <<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<" over "<<over;
    if(argc==11) std::cout<<" threads "<<threads;
    std::cout<<"\n";
    std::cout<<"# sweep scores[0..K-1] endpoint_plaquettes[4+8,6+6] endpoint_replica_labels[0,1]\n";
    for(int s=1;s<=warm+measured;++s) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if(threads>1)
#endif
        for(int j=0;j<k;++j) {
            Random& local_rng=window_rng.empty()?rng:*window_rng[j];
            double lambda=double(j)/(k-1);geo.sweep(fields[j],local_rng,beta,lambda);
            for(int v=0;v<over;++v)geo.sweep(fields[j],local_rng,beta,lambda,true);
            scores[j]=geo.score(fields[j],beta);
        }
        for(int j=s%2;j<k-1;j+=2) {
            if(s>warm) ++attempt[j];
            if(std::log(rng.uniform())<(scores[j]-scores[j+1])/(k-1)) {
                fields[j].swap(fields[j+1]);std::swap(scores[j],scores[j+1]);std::swap(labels[j],labels[j+1]);
                if(s>warm)++accept[j];
            }
        }
        if(argc==11 && s>warm) {
            for(int end=0;end<2;++end) {
                int label=labels[end==0?0:k-1];
                if(last_end[label]>=0 && last_end[label]!=end) ++crossings[label];
                last_end[label]=end;
            }
        }
        if(s>warm && (s-warm)%stride==0) {
            std::cout<<s-warm;for(double v:scores)std::cout<<' '<<v;
            std::cout<<' '<<geo.action(fields.front(),0)/geo.faces()<<' '<<geo.action(fields.back(),1)/geo.faces()
                     <<' '<<labels.front()<<' '<<labels.back()<<'\n';
        }
    }
    if(argc==11) {
        std::cout<<"# all_sweep_end_crossings";
        for(int n:crossings)std::cout<<' '<<n;
        std::cout<<'\n';
    }
    std::cout<<"# swaps";for(int j=0;j<k-1;++j)std::cout<<' '<<accept[j]<<'/'<<attempt[j];std::cout<<'\n';
}
