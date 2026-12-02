// Ordinary Wilson action. The separate twisted-geometry library is used only in --check.
#define YM_MIXED_SLICE_LIBRARY
#include "mixed_slice_measure.cpp"

namespace ordinary {
using Field=std::vector<Q>;
using Path=std::array<int,3>;
using Loop=std::array<int,4>;

struct Ratio {
    static constexpr int scale=32768, limit=16*scale;
    std::vector<double> values;
    Ratio():values(limit+1) {
        for(int i=1;i<=limit;++i) {
            const double k=double(i)/scale;
            double den=80;
            for(int n=78;n>=4;n-=2) den=n+k*k/den;
            values[i]=k/den;
        }
    }
    double operator()(double k) const {
        if(k<0 || k>=16) throw std::domain_error("Bessel table range");
        double pos=k*scale;
        int i=int(pos);
        return values[i]+(pos-i)*(values[i+1]-values[i]);
    }
};

class Lattice {
    int L,N,V;
    std::vector<std::array<Path,6>> paths;
    std::vector<Loop> faces;
    static void put(Field& u,int e,const Q& q) {u[e]=q;u[e^1]=inverse(q);}
    static int link(int site,int mu) {return 2*(4*site+mu);}
    int head(int site,int mu) const {
        int stride=mu==0?V:(mu==1?1:(mu==2?L:L*L)),len=mu==0?N:L;
        return site+stride*((site/stride)%len==len-1?1-len:1);
    }
    Q local(const Field& u,int i) const {
        Q h{};
        for(const auto& a:paths[i]) {
            Q p=mul(mul(u[a[0]],u[a[1]]),u[a[2]]);
            for(int c=0;c<4;++c)h[c]+=p[c];
        }
        return h;
    }
public:
    Lattice(int l,int n):L(l),N(n),V(l*l*l),paths(4*V*n) {
        if(l<3||n<3) throw std::invalid_argument("at least three sites per axis");
        std::vector<int> used(paths.size());
        for(int site=0;site<V*N;++site)for(int mu=0;mu<4;++mu)for(int nu=mu+1;nu<4;++nu) {
            if(head(head(site,mu),nu)!=head(head(site,nu),mu)) throw std::logic_error("open face");
            Loop f={link(site,mu),link(head(site,mu),nu),link(head(site,nu),mu)^1,link(site,nu)^1};
            faces.push_back(f);
            for(int j=0;j<4;++j) {
                int e=f[j],a=f[(j+1)%4],b=f[(j+2)%4],c=f[(j+3)%4];
                if(used[e/2]>=6)throw std::logic_error("duplicate staple");
                paths[e/2][used[e/2]++]=e%2?Path{a,b,c}:Path{c^1,b^1,a^1};
            }
        }
        if(int(faces.size())!=6*V*N||*std::min_element(used.begin(),used.end())!=6)
            throw std::logic_error("incorrect Wilson multiplicities");
    }
    Field start(Random& rng,bool hot) const {
        Field u(2*paths.size());
        for(int e=0;e<int(u.size());e+=2)put(u,e,hot?rng.haar():identity);
        return u;
    }
    double action(const Field& u) const {
        double v=0;
        for(const auto& f:faces)
            v+=dot(mul(u[f[0]],u[f[1]]),mul(u[f[3]^1],u[f[2]^1]));
        return v;
    }
    int count() const {return int(faces.size());}
    template<bool Over>
    double sweep(Field& u,Random& rng,double beta,const Ratio& ratio,bool collect=false) const {
        double rb=0;
        for(int i=0;i<int(paths.size());++i) {
            Q h=local(u,i);double r2=dot(h,h);
            if(r2<1e-28){if(!Over)put(u,2*i,rng.haar());continue;}
            if constexpr(Over) {
                double scale=2*dot(u[2*i],h)/r2;
                Q q;for(int c=0;c<4;++c)q[c]=scale*h[c]-u[2*i][c];
                put(u,2*i,q);
            } else {
                double r=std::sqrt(r2);
                if(collect)rb+=r*ratio(beta*r);
                for(double& v:h)v/=r;
                put(u,2*i,mul(h,rng.central(beta*r)));
            }
        }
        return rb/(4*faces.size());
    }
    void check(const Ratio& ratio) const {
        slice::Box ref(L,N,L/3,0);Random rng(8330793+N);auto u=start(rng,true);
        auto equal=[](double x,double y){if(std::abs(x-y)>3e-9)throw std::logic_error("action check");};
        equal(count(),action(start(rng,false)));equal(ref.action(u),action(u));
        double sum=0;for(int i=0;i<int(paths.size());++i)sum+=dot(local(u,i),u[2*i]);
        equal(sum,4*action(u));
        for(int i=0;i<int(paths.size());i+=277) {
            Q old=u[2*i],q=rng.haar(),h=local(u,i);double oldact=action(u);
            put(u,2*i,q);equal(action(u)-oldact,dot(h,q)-dot(h,old));}
        Field v=u;Random ra(93258),rb(93258);
        ref.sweep(v,2.510363,ra);sweep<false>(u,rb,2.510363,ratio);
        equal(action(u),ref.action(v));double before=action(u);
        sweep<true>(u,rb,2.510363,ratio);equal(before,action(u));
        for(double k:{.011, .87, 3.3, 7.51, 15.8})
            if(std::abs(ratio(k)-std::cyl_bessel_i(2.,k)/std::cyl_bessel_i(1.,k))>1e-9)
                throw std::logic_error("Bessel interpolation failed");
    }
};
}

int main(int argc,char** argv) {
    ordinary::Ratio ratio;
    if(argc==2 && std::string(argv[1])=="--check") {
        for(int n:{4,6,8})ordinary::Lattice(6,n).check(ratio);
        std::cout<<"N=4,6,8: periodic Box, all-link sum, staples, seeded heat bath, overrelaxation, Bessel passed\n";
        return 0;
    }
    if(argc!=2)throw std::invalid_argument("N; feed jobs: node chain beta seed hot warm measured block");
    int n=std::stoi(argv[1]),node,chain,hot,warm,measured,block;
    ordinary::Lattice lattice(6,n);double beta;uint64_t seed;
    std::cout<<std::setprecision(16);
    while(std::cin>>node>>chain>>beta>>seed>>hot>>warm>>measured>>block) {
        if(node<=0||!std::isfinite(beta)||beta<=0||beta>2.511||block<=0||
           warm<0||measured<=0||measured%block||(hot!=0&&hot!=1)) throw std::invalid_argument("job");
        Random rng(seed);auto u=lattice.start(rng,hot);double raw=0,rb=0;
        for(int sw=1;sw<=warm+measured;++sw) {
            bool save=sw>warm;
            double v=lattice.sweep<false>(u,rng,beta,ratio,save);
            lattice.sweep<true>(u,rng,beta,ratio);
            if(!save)continue;
            rb+=v;raw+=lattice.action(u)/lattice.count();
            if((sw-warm)%block==0) {
                std::cout<<n<<','<<node<<','<<chain<<','<<beta<<','<<seed<<','<<hot<<','
                         <<(sw-warm)/block<<','<<rb/block<<','<<raw/block<<'\n';
                rb=raw=0;
            }
        }
        std::cout.flush();
    }
}
