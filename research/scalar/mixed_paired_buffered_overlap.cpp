// Ordinary four-dimensional Wilson replica sewing for unequal time lengths.
#define YM_SEWN_NO_MAIN
#include "mixed_paired_sewn.cpp"

namespace buffered {
using sewn::Field;
using sewn::Plaquette;
using sewn::Incident;
using sewn::Staple;
using sewn::install;
using sewn::value;

class Box {
    int side, first, total, volume;
    std::array<std::vector<Plaquette>, 3> faces;
    std::vector<Incident> table;

    bool seam(int t) const { return t == first - 1 || t == total - 1; }
    int link(int t, int x, int mu, bool cross=false) const {
        if (mu == 0 && cross && seam(t))
            return 2 * (4*total*volume + (t == first-1 ? 0 : volume) + x);
        return 2 * (4*(t*volume + x) + mu);
    }
    int offset(int x, int mu) const {
        const int stride = mu == 1 ? 1 : (mu == 2 ? side : side*side);
        return x + stride * ((x / stride) % side == side-1 ? 1-side : 1);
    }
    int lid(int t, bool cross) const {
        if (cross) return (t+1) % total;
        if (t == first-1) return 0;
        return t == total-1 ? first : t+1;
    }
    void add(int group, Plaquette p) {
        faces[group].push_back(p);
        for (int j = 0; j < 4; ++j) {
            auto& item = table[p[j]/2];
            if (item.size == 8) throw std::logic_error("plaquette degree");
            const int a=p[(j+1)%4], b=p[(j+2)%4], c=p[(j+3)%4];
            item.paths[item.size++] = (p[j]&1) ? Staple{a,b,c,group,-1}
                                                 : Staple{c^1,b^1,a^1,group,-1};
        }
    }
    double group_sum(const Field& f, int group) const {
        double out=0.;
        for (const auto& p : faces[group]) out += value(f, p);
        return out;
    }
    Q staple(const Field& f, size_t e, double lambda) const {
        const double weights[] = {1., 1-lambda, lambda};
        Q out{};
        for (int j=0; j<table[e].size; ++j) {
            const auto& p=table[e].paths[j];
            const Q u=mul(mul(f[p.a],f[p.b]),f[p.c]);
            for (int k=0; k<4; ++k) out[k] += weights[p.group]*u[k];
        }
        return out;
    }

public:
    Box(int space, int one, int two) :
        side(space), first(one), total(one+two), volume(space*space*space),
        table(4*total*volume+2*volume) {
        if (side<2 || one<2 || two<2) throw std::invalid_argument("minimum period is two");
        for (int t=0; t<total; ++t) for (int x=0; x<volume; ++x) {
            for (int i=1; i<=3; ++i) for (int j=i+1; j<=3; ++j)
                add(0, {link(t,x,i),link(t,offset(x,i),j),link(t,offset(x,j),i)^1,link(t,x,j)^1});
            for (int i=1; i<=3; ++i) {
                auto temporal = [&](bool cross) {
                    return Plaquette{link(t,x,0,cross),link(lid(t,cross),x,i),
                                     link(t,offset(x,i),0,cross)^1,link(t,x,i)^1};
                };
                add(seam(t) ? 1 : 0, temporal(false));
                if (seam(t)) add(2,temporal(true));
            }
        }
        if (faces[1].size()!=size_t(6*volume) || faces[2].size()!=size_t(6*volume) ||
            faces[0].size()!=size_t(6*total*volume-6*volume))
            throw std::logic_error("face count");
    }
    Field initial(Random& rng, bool hot) const {
        Field f(2*table.size());
        for (int e=0; e<int(f.size()); e+=2) install(f,e,hot?rng.haar():identity);
        return f;
    }
    double action(const Field& f, double lambda) const {
        return group_sum(f,0) + (1-lambda)*group_sum(f,1) + lambda*group_sum(f,2);
    }
    double score(const Field& f, double beta) const {
        return beta*(group_sum(f,2)-group_sum(f,1));
    }
    int signature(const Field& f, int t, int x) const {
        int bits=0;
        for (int d=1; d<=3; ++d) {
            Q path=identity;
            int v=x;
            for (int step=0; step<side; ++step) {
                path=mul(path,f[link(t,v,d)]);
                v=offset(v,d);
            }
            if (path[0]==0.) throw std::logic_error("degenerate spatial winding sign");
            if (path[0]<0.) bits|=1<<(d-1);
        }
        return bits;
    }
    std::array<int,4> winding_counts(const Field& f) const {
        if (2*first!=total || first%2) throw std::logic_error("equal even ordinary periods required");
        std::array<int,4> bins{};
        for (int t=0;t<total;++t) for (int x=0;x<volume;++x) {
            const int reverse=(t/first)*first+(t+first/2)%first;
            const unsigned change=unsigned(signature(f,t,x)^signature(f,reverse,x));
            ++bins[__builtin_popcount(change)];
        }
        return bins;
    }
    int face_count() const {return 6*total*volume;}
    void sweep(Field& f, Random& rng, double beta, double lambda) const {
        for (size_t e=0; e<table.size(); ++e) {
            Q s=staple(f,e,lambda);
            const double norm=std::sqrt(dot(s,s));
            if (norm==0.) install(f,2*e,rng.haar());
            else {
                for (double& x:s) x/=norm;
                install(f,2*e,mul(s,rng.central(beta*norm)));
            }
        }
    }
    void check(Random& rng) const {
        auto f=initial(rng,true), proposal=initial(rng,true), transformed=f;
        const double lambda=.3691;
        std::vector<double> differences(table.size(),0.);
        double worst=0.;
        for (int cross=0; cross<2; ++cross) {
            double s=0.;
            std::vector<std::pair<int,int>> periods;
            if (cross) periods={{0,total}};
            else periods={{0,first},{first,total-first}};
            for (auto [start,extent]:periods) for (int u=0; u<extent; ++u)
                for (int x=0; x<volume; ++x) for (int i=0; i<4; ++i) for (int j=i+1;j<4;++j) {
                    auto shift=[&](int d) {
                        return d==0 ? std::pair{start+(u+1)%extent,x} : std::pair{start+u,offset(x,d)};
                    };
                    const auto [ti,xi]=shift(i);const auto [tj,xj]=shift(j);
                    Plaquette p{link(start+u,x,i,cross),link(ti,xi,j,cross),
                                link(tj,xj,i,cross)^1,link(start+u,x,j,cross)^1};
                    const double old=value(f,p);
                    s+=old;
                    for (int oriented : p) {
                        const int e=oriented&~1;
                        const Q save=f[e];install(f,e,proposal[e]);
                        differences[e/2] += (cross?lambda:1-lambda)*(value(f,p)-old);
                        install(f,e,save);
                    }
                }
            worst=std::max(worst,std::abs(s-action(f,cross)));
        }
        for (size_t e=0; e<table.size(); ++e) {
            Q s=staple(f,e,lambda);
            worst=std::max(worst,std::abs(differences[e]-dot(s,proposal[2*e])+dot(s,f[2*e])));
        }
        std::vector<Q> g(total*volume);
        for (auto& q:g) q=rng.haar();
        for (int t=0; t<total; ++t) for (int x=0; x<volume; ++x)
            for (int d=0; d<4; ++d) for (int c=0; c<=(d==0 && seam(t)); ++c) {
                int e=link(t,x,d,c), tail=t*volume+x;
                int head=d? t*volume+offset(x,d) : lid(t,c)*volume+x;
                install(transformed,e,mul(mul(g[tail],f[e]),inverse(g[head])));
            }
        worst=std::max({worst,std::abs(action(f,lambda)-action(transformed,lambda)),
                        std::abs(score(f,1)-score(transformed,1))});
        for (int t=0;t<total;++t) for (int x=0;x<volume;++x)
            if (signature(f,t,x)!=signature(transformed,t,x)) throw std::logic_error("winding gauge");
        auto center=f;
        for (int t=0;t<total;++t) for (int x=0;x<volume;++x) for (int d : {1,3}) {
            if (offset(x,d)>=x) continue;
            int e=link(t,x,d);
            Q q=center[e];for(double& v:q)v=-v;
            install(center,e,q);
        }
        for (int t=0;t<total;++t) for (int x=0;x<volume;++x)
            if ((signature(f,t,x)^signature(center,t,x))!=5) throw std::logic_error("center action");
        worst=std::max(worst,std::abs(action(center,lambda)-action(f,lambda)));
        if (worst>1e-10) throw std::logic_error("independent geometry, local action or gauge check failed");
        std::cout<<"ordinary lengths "<<first<<" "<<total-first<<" all-link/gauge error "<<worst<<"\n";
    }
};
}

int main(int argc, char** argv) {
    if (argc==2 && std::string(argv[1])=="--check") {
        Random rng(202601279);
        for (auto [a,b]:{std::pair{2,2},{2,4},{4,4},{3,5}}) buffered::Box(2,a,b).check(rng);
        return 0;
    }
    if (argc==5 && std::string(argv[1])=="--windings") {
        const int warm=std::stoi(argv[2]);
        const auto seed=std::stoull(argv[3]);
        const bool hot=std::stoi(argv[4]);
        const int count=24576, stride=4;
        buffered::Box box(2,4,4);
        Random rng(seed);
        auto field=box.initial(rng,hot);
        std::cout<<"# 2^3 ordinary (4,4) beta 2.299188 warm "<<warm<<" count "<<count
                 <<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<"\n# sweep n0 n1 n2 n3\n";
        for (int sw=1;sw<=warm+count;++sw) {
            box.sweep(field,rng,2.299188,0.);
            if (sw>warm && (sw-warm)%stride==0) {
                std::cout<<sw-warm;
                for (auto n:box.winding_counts(field)) std::cout<<' '<<n;
                std::cout<<'\n';
            }
        }
        return 0;
    }
    if (argc!=9) return 2;
    const int a=std::stoi(argv[1]), b=std::stoi(argv[2]), windows=std::stoi(argv[3]);
    const int warm=std::stoi(argv[4]), count=std::stoi(argv[5]), stride=std::stoi(argv[6]);
    const auto seed=std::stoull(argv[7]);
    const bool hot=std::stoi(argv[8]);
    if (windows<3 || warm<0 || count<1 || stride<1 || count%stride) return 2;
    constexpr double beta=2.299188;
    buffered::Box box(2,a,b);
    Random rng(seed);
    std::vector<sewn::Field> fields;
    std::vector<int> labels(windows), accepted(windows-1), tried(windows-1);
    std::vector<double> score(windows);
    for (int j=0;j<windows;++j) fields.push_back(box.initial(rng,hot));
    std::iota(labels.begin(),labels.end(),0);
    std::cout<<std::setprecision(12)<<"# L 2 T "<<a<<" T2 "<<b<<" beta "<<beta
             <<" K "<<windows<<" warm "<<warm<<" measured "<<count<<" stride "<<stride
             <<" seed "<<seed<<" hot "<<hot<<" sewn 1\n";
    std::cout<<"# sweep scores endpoint_plaquettes endpoint_walker_ids\n";
    for (int s=1;s<=warm+count;++s) {
        for(int j=0;j<windows;++j) {
            box.sweep(fields[j],rng,beta,double(j)/(windows-1));
            score[j]=box.score(fields[j],beta);
        }
        for(int j=s%2;j<windows-1;j+=2) {
            if(s>warm) ++tried[j];
            if(std::log(rng.uniform())<(score[j]-score[j+1])/(windows-1)) {
                fields[j].swap(fields[j+1]);
                std::swap(score[j],score[j+1]);
                std::swap(labels[j],labels[j+1]);
                if(s>warm) ++accepted[j];
            }
        }
        if(s>warm && (s-warm)%stride==0) {
            std::cout<<s-warm;
            for(double w:score) std::cout<<' '<<w;
            std::cout<<' '<<box.action(fields.front(),0)/box.face_count()
                     <<' '<<box.action(fields.back(),1)/box.face_count()
                     <<' '<<labels.front()<<' '<<labels.back()<<'\n';
        }
    }
    std::cout<<"# swaps";
    for(int j=0;j<windows-1;++j) std::cout<<' '<<accepted[j]<<'/'<<tried[j];
    std::cout<<'\n';
}
