// An elementary translation of a temporal seam in the periodic SU(2) Wilson integral.
// Compile as a standalone program. The old sampler supplies quaternion and random primitives.
#define main original_wilson_sampler_main
#include "../slabs/heatbath.cpp"
#undef main
#include <numeric>

namespace seam {
using Field = std::vector<Q>; // forward and inverse are adjacent
struct Path { std::array<int,8> edges{}; int size,group; };

int reverse(int edge) { return edge^1; }
void put(Field& f,int edge,const Q& q) { f[edge]=q; f[reverse(edge)]=inverse(q); }
Q product(const Field& f,const Path& p) {
    Q q=mul(f[p.edges[0]],f[p.edges[1]]);
    for(int k=2;k<p.size;++k) q=mul(q,f[p.edges[k]]);
    return q;
}

class Geometry {
    int L,T,V,branch,axis,distance;
    std::vector<Path> faces;
    std::vector<std::vector<Path>> staples;
    std::vector<Path> contrast;
    int link(int t,int x,int mu) const { return 2*(4*(t*V+x)+mu); }
    int shift(int x,int mu) const {
        int d=mu==1?1:(mu==2?L:L*L);
        return x+d*((x/d)%L==L-1?1-L:1);
    }
    int displaced(int x,int mu) const {
        for(int j=0;j<distance;++j) x=shift(x,mu);
        return x;
    }
    int base(int x) const {return branch==0?x:displaced(x,1);}
    void add(int group,std::initializer_list<int> edges) {
        Path p{{},int(edges.size()),group};
        std::copy(edges.begin(),edges.end(),p.edges.begin());
        faces.push_back(p);
        if(group) contrast.push_back(p);
        for(int k=0;k<p.size;++k) {
            Path s{{},p.size-1,group};
            for(int j=1;j<p.size;++j) {
                int ix=(k+j)%p.size;
                s.edges[j-1]=p.edges[k]%2?p.edges[ix]:reverse(p.edges[(k+p.size-j)%p.size]);
                if(p.edges[ix]/2==p.edges[k]/2) throw std::runtime_error("repeated edge");
            }
            staples[p.edges[k]/2].push_back(s);
        }
    }
public:
    Geometry(int l,int t,int b,int d=1):L(l),T(t),V(l*l*l),branch(b),axis(b+1),distance(d),staples(4*t*V) {
        if(L<2||T<2||(branch!=0&&branch!=1)||d<1||d>2||d>=L) throw std::invalid_argument("invalid lattice");
        for(int s=0;s<T;++s) for(int x=0;x<V;++x) {
            for(int i=1;i<4;++i) for(int j=i+1;j<4;++j) {
                add(0,{link(s,x,i),link(s,shift(x,i),j),reverse(link(s,shift(x,j),i)),reverse(link(s,x,j))});
            }
            for(int i=1;i<4;++i) {
                int s1=(s+1)%T,y=s+1==T?base(x):x;
                int h=link(s,x,0),he=reverse(link(s,shift(x,i),0)),last=reverse(link(s,x,i));
                bool changed=s+1==T&&i!=axis;
                add(changed?1:0,{h,link(s1,y,i),he,last});
                if(changed) {
                    int y1=shift(y,axis),z=shift(y,i);
                    if(distance==1) add(2,{h,link(s1,y,axis),link(s1,y1,i),reverse(link(s1,z,axis)),he,last});
                    else add(2,{h,link(s1,y,axis),link(s1,y1,axis),link(s1,shift(y1,axis),i),
                                reverse(link(s1,shift(z,axis),axis)),reverse(link(s1,z,axis)),he,last});
                }
            }
        }
        if(faces.size()!=size_t(6*T*V+2*V)||contrast.size()!=size_t(4*V))
            throw std::runtime_error("face counts");
    }
    int nfaces() const {return 6*T*V;}
    Field initial(bool hot,Random& rng) const {
        Field f(2*staples.size());
        for(int e=0;e<int(f.size());e+=2) put(f,e,hot?rng.haar():identity);
        return f;
    }
    Q local(const Field& f,int index,double lam) const {
        const double weight[3]={1,1-lam,lam};
        Q h{};
        for(const Path& p:staples[index]) {
            double w=weight[p.group];
            if(w==0) continue;
            Q s=product(f,p);
            for(int i=0;i<4;++i) h[i]+=w*s[i];
        }
        return h;
    }
    void sweep(Field& f,double beta,double lam,Random& rng) const {
        for(int index=0;index<int(staples.size());++index) {
            Q h=local(f,index,lam);
            double len=std::sqrt(dot(h,h));
            if(len<=1e-14) {put(f,2*index,rng.haar());continue;}
            for(double& z:h)z/=len;
            put(f,2*index,mul(h,rng.central(beta*len)));
        }
    }
    double dscore(const Field& f,double beta) const {
        double d=0;
        for(const Path& p:contrast) d+=(p.group==2?1:-1)*product(f,p)[0];
        return beta*d;
    }
    double action(const Field& f,double lam) const {
        const double weight[3]={1,1-lam,lam};
        double s=0;
        for(const Path& p:faces) s+=weight[p.group]*product(f,p)[0];
        return s;
    }
    // Independent direct four-edge geometry on the base or translated torus.
    double direct(const Field& f,bool translated) const {
        Field raw=f;
        if(translated) for(int x=0;x<V;++x) {
            int e=link(T-1,x,0);
            Q h=f[e];int y=base(x);
            for(int j=0;j<distance;++j) { h=mul(h,f[link(0,y,axis)]); y=shift(y,axis); }
            put(raw,e,h);
        }
        auto head=[&](int site,int mu) {
            int t=site/V,x=site%V;
            if(mu!=0) return t*V+shift(x,mu);
            if(t+1<T) return site+V;
            return translated?displaced(base(x),axis):base(x);
        };
        double trace=0;
        for(int site=0;site<T*V;++site) for(int mu=0;mu<4;++mu) for(int nu=mu+1;nu<4;++nu) {
            Q a=mul(raw[2*(4*site+mu)],raw[2*(4*head(site,mu)+nu)]);
            Q b=mul(raw[2*(4*site+nu)],raw[2*(4*head(site,nu)+mu)]);
            trace+=dot(a,b);
        }
        return trace;
    }
    void check(Random& rng) const {
        Field f=initial(true,rng),g=f;
        std::vector<Q> gauge(T*V);
        for(Q& z:gauge) z=rng.haar();
        for(int t=0;t<T;++t) for(int x=0;x<V;++x) for(int mu=0;mu<4;++mu) {
            int e=link(t,x,mu),to=mu?t*V+shift(x,mu):(t+1<T?(t+1)*V+x:base(x));
            put(g,e,mul(mul(gauge[t*V+x],f[e]),inverse(gauge[to])));
        }
        auto close=[](double a,double b) {
            if(std::abs(a-b)>2e-10) throw std::runtime_error("geometry or staple self-test");
        };
        close(action(f,0),direct(f,false)); close(action(f,1),direct(f,true));
        close(action(f,0.37),action(g,0.37));close(dscore(f,2.3),dscore(g,2.3));
        close(action(f,1)-action(f,0),dscore(f,1));
        close(action(initial(false,rng),0.4),nfaces());
        for(int index=0;index<int(staples.size());++index) {
            Q h=local(f,index,0.37),old=f[2*index],z=rng.haar();
            double before=action(f,0.37);
            put(f,2*index,z);
            close(action(f,0.37)-before,dot(h,z)-dot(h,old));
        }
    }
};
}

int main(int argc,char** argv) {
    if(argc==6 && std::string(argv[1])=="--check-geometry") {
        Random rng(173150087);
        seam::Geometry(std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5])).check(rng);
        return 0;
    }
    if(argc==2&&std::string(argv[1])=="--check-deep") {
        Random rng(2315567);
        for(int t:{8,10}) for(int b:{0,1}) seam::Geometry(6,t,b,2).check(rng);
        std::cout<<"L=6 T=8,10 displacement=2: both branches passed geometry checks\n";
        return 0;
    }
    if(argc==2&&std::string(argv[1])=="--check") {
        Random rng(88701);
        for(int b=0;b<2;++b) for(int l:{2,3}) for(int t:{2,3}) seam::Geometry(l,t,b).check(rng);
        std::cout<<"endpoint, gauge and all-link staple checks passed\n";
        return 0;
    }
    if(argc==2&&std::string(argv[1])=="--check-fine") {
        Random rng(4126513);
        for(int b=0;b<2;++b) for(int t:{4,6}) seam::Geometry(6,t,b,2).check(rng);
        std::cout<<"L=6 T=4,6 displacement=2: both endpoints, local gauge and every staple passed\n";
        return 0;
    }
    if(argc!=11&&argc!=12) {
        std::cerr<<"L T beta branch windows warmup measured stride seed hot(1)/cold(0) [displacement]\n";return 2;
    }
    int l=std::stoi(argv[1]),t=std::stoi(argv[2]),branch=std::stoi(argv[4]),k=std::stoi(argv[5]);
    int warm=std::stoi(argv[6]),measured=std::stoi(argv[7]),stride=std::stoi(argv[8]);
    double beta=std::stod(argv[3]); uint64_t seed=std::stoull(argv[9]); bool hot=std::stoi(argv[10])!=0;
    if(k<2||warm<0||measured<=0||stride<=0||beta<0) throw std::invalid_argument("chain settings");
    int distance=argc==12?std::stoi(argv[11]):1;
    Random rng(seed);seam::Geometry geom(l,t,branch,distance);
    std::vector<seam::Field> fields;
    std::vector<int> labels(k);std::iota(labels.begin(),labels.end(),0);
    for(int j=0;j<k;++j) fields.push_back(geom.initial(hot,rng));
    std::vector<double> score(k);std::vector<int> attempts(k-1),accept(k-1);
    std::cout<<std::setprecision(9)<<"# L "<<l<<" T "<<t<<" beta "<<beta<<" branch "<<branch<<" K "<<k
             <<" warm "<<warm<<" measured "<<measured<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot
             <<" shift "<<distance<<"\n";
    std::cout<<"# sweep scores[0..K-1] endpoint_plaquettes[0,1] endpoint_replica_labels[0,1]\n";
    for(int sw=1;sw<=warm+measured;++sw) {
        for(int j=0;j<k;++j) {
            geom.sweep(fields[j],beta,double(j)/(k-1),rng);
            score[j]=geom.dscore(fields[j],beta);
        }
        for(int j=sw%2;j<k-1;j+=2) {
            if(sw>warm) ++attempts[j];
            if(std::log(rng.uniform())<(score[j]-score[j+1])/(k-1)) {
                fields[j].swap(fields[j+1]);std::swap(score[j],score[j+1]);std::swap(labels[j],labels[j+1]);
                if(sw>warm)++accept[j];
            }
        }
        if(sw>warm&&(sw-warm)%stride==0) {
            std::cout<<sw-warm;
            for(double d:score) std::cout<<' '<<d;
            std::cout<<' '<<geom.action(fields.front(),0)/geom.nfaces()<<' '
                     <<geom.action(fields.back(),1)/geom.nfaces()<<' '<<labels.front()<<' '<<labels.back()<<'\n';
        }
    }
    std::cout<<"# swaps";
    for(int j=0;j<k-1;++j) std::cout<<' '<<accept[j]<<'/'<<attempts[j];
    std::cout<<'\n';
}
