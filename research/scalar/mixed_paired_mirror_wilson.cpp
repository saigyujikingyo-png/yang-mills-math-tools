// Fixed-endpoint conditional Wilson chains inside a positive character-projected circle.
// Use the earlier sampler's public chart and complete outer update.
#define YM_PROJECTED_WILSON_NO_MAIN
#include "mixed_character_overlap.cpp"

namespace mirror {
using namespace chars;
constexpr int N=8, copies=4, depths=4, components=5;
constexpr std::array<int,depths> lag{0,1,4,12};
using Depths=std::array<double,depths>;
using Output=std::array<double,depths*components+5>;
using Loops=std::array<std::array<int,3>,6>;
using Geometry=std::array<std::array<Loops,16>,4*N*V>;

int advance(int site,int dir,const Labels& tags) {
    const int t=site/V, r=site%V;
    return dir==0?((t+1)%N)*V+(r^tags[t]):t*V+moved(r,dir);
}

// Build restricted staples by enumerating plaquette boundaries, independently
// of the previous sampler's direct forward/backward three-link paths.
Geometry reflected_geometry() {
    Geometry table{};
    for(int t=0;t<N;++t) for(int k=0;k<16;++k) {
        Labels tags(N);tags[t]=k%4;tags[(t+N-1)%N]=k/4;
        std::array<int,4*V> count{};
        for(int x=0;x<N*V;++x) for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
            const std::array<int,4> loop{id(x,i),id(advance(x,i,tags),j),
                id(advance(x,j,tags),i)^1,id(x,j)^1};
            for(int p=0;p<4;++p) {
                int e=loop[p]/2;
                if(e/(4*V)!=t) continue;
                const int a=loop[(p+1)%4], b=loop[(p+2)%4], c=loop[(p+3)%4];
                auto& s=table[e][k][count[e%(4*V)]++];
                s=(loop[p]&1)?Triple{a,b,c}:Triple{c^1,b^1,a^1};
            }
        }
        if(std::any_of(count.begin(),count.end(),[](int x){return x!=6;}))
            throw std::logic_error("plaquette incidence");
    }
    return table;
}

double projected(const Chart& c) {
    return c.prob[0]-c.prob[1]-c.prob[2]+c.prob[3];
}

class Conditional {
    const Box& box;
    Geometry geometry;
public:
    explicit Conditional(const Box& b):box(b),geometry(reflected_geometry()) {}
    Q field_at(const Field& f,const Labels& g,int e)const {
        const int t=e/(4*V);
        const int k=4*g[(t+N-1)%N]+g[t];
        Q sum{};
        for(const auto& p:geometry[e][k]) {
            const auto a=mul(mul(f[p[0]],f[p[1]]),f[p[2]]);
            for(int j=0;j<4;++j) sum[j]+=a[j];
        }
        return sum;
    }
    double sign_mean(const Field& f,const Labels& g,int start,int b) const {
        double out=1.;
        for(int d=0;d<b;++d) {
            int t=(start+d)%N;out*=projected(box.chart(f,t,g[t]));
        }
        return out;
    }
    double sweep(Field& f,Labels& g,int start,int b,Random& random) const {
        for(int d=0;d<b;++d) {
            const int t=(start+d)%N;
            for(int r=0;r<V;++r) for(int dir=0;dir<(d==0?1:4);++dir) {
                const int e=4*(t*V+r)+dir;
                auto s=field_at(f,g,e);const double norm=std::sqrt(dot(s,s));
                if(norm==0.) set(f,2*e,random.haar());
                else {
                    for(auto& component:s) component/=norm;
                    set(f,2*e,mul(s,random.central(beta*norm)));
                }
            }
        }
        double prod=1.;
        for(int d=0;d<b;++d) {
            const int t=(start+d)%N;const auto c=box.chart(f,t,g[t]);
            prod*=projected(c);
            double u=random.uniform();int h=0;
            while(h<3 && u>=c.prob[h]) {u-=c.prob[h];++h;}
            box.install(f,g,t,c,h);
        }
        return prod;
    }
};

std::uint64_t mix(std::uint64_t state) {
    state+=0x9e3779b97f4a7c15ULL;
    state=(state^(state>>30))*0xbf58476d1ce4e5b9ULL;
    state=(state^(state>>27))*0x94d049bb133111ebULL;
    return state^(state>>31);
}

Depths upper_moment(const Conditional& kernel,const Field& original,const Labels& tags,
                    int start,int b,std::uint64_t seed) {
    Depths result{},sums{},squares{};
    const double initial=kernel.sign_mean(original,tags,start,b);
    result[0]=initial*initial;
    for(int i=0;i<copies;++i) {
        Random random(mix(seed+i));Field f=original;Labels g=tags;int obs=1;
        for(int m=1;m<=lag.back();++m) {
            const double val=kernel.sweep(f,g,start,b,random);
            if(m!=lag[obs]) continue;
            sums[obs]+=val;squares[obs]+=val*val;++obs;
        }
    }
    for(int m=1;m<depths;++m)
        result[m]=(sums[m]*sums[m]-squares[m])/(copies*(copies-1));
    return result;
}

Output measure(const Conditional& kernel,const Box& box,const Field& f,const Labels& g,
               int ref,std::uint64_t seed) {
    std::array<std::array<Depths,2>,2> moments;
    for(int len=0;len<2;++len) for(int side=0;side<2;++side) {
        int b=2+len,start=(ref+N-side*b)%N;
        moments[len][side]=upper_moment(kernel,f,g,start,b,mix(seed+4*len+side));
    }
    Output out{};
    for(int m=0;m<depths;++m) {
        const double l=moments[0][0][m],r=moments[0][1][m];
        const double u=moments[1][0][m],v=moments[1][1][m];
        int idx=m*components;
        out[idx]=.5*(l+r);out[idx+1]=.5*(u+v);
        out[idx+2]=l*r;out[idx+3]=.5*(u*r+v*l);out[idx+4]=u*v;
    }
    const int footer=depths*components;
    out[footer]=box.action(f,g)/(6*N*V);
    out[footer+1]=kernel.sign_mean(f,g,ref,N);
    out[footer+2]=character(std::accumulate(g.begin(),g.end(),0,std::bit_xor<int>()));
    const auto& a=moments[0];const auto& b=moments[1];
    out[footer+3]=a[0].back()-a[1].back();
    out[footer+4]=b[0].back()-b[1].back();
    return out;
}

void self_check() {
    Box box(N);Conditional kernel(box);Random rng(89314662113);
    double actionerr=0.,signerr=0.,chart_error=0.;bool changed_space=false,changed_time=false;
    for(int total=0;total<4;++total) {
        Field f=box.initial(rng,true);Labels g(N);
        for(int t=0;t<N-1;++t)g[t]=(t*3+total)%4;
        g.back()=std::accumulate(g.begin(),g.end()-1,total,std::bit_xor<int>());
        const double base=box.action(f,g);
        for(int e=0;e<4*N*V;++e) {
            auto old=f[2*e],fresh=rng.haar();auto s=kernel.field_at(f,g,e);
            set(f,2*e,fresh);
            actionerr=std::max(actionerr,std::abs(box.action(f,g)-base-dot(s,fresh)+dot(s,old)));
            set(f,2*e,old);
        }
        std::vector<Q> rotation(V*N);
        for(auto& v:rotation)v=rng.haar();
        Field gauge=f;
        for(int e=0;e<4*N*V;++e) {
            int site=e/4,dir=e%4;
            set(gauge,2*e,mul(mul(rotation[site],f[2*e]),inverse(rotation[advance(site,dir,g)])));
        }
        for(int start=0;start<N;++start) for(int b:{2,3}) {
            signerr=std::max(signerr,std::abs(kernel.sign_mean(gauge,g,start,b)-kernel.sign_mean(f,g,start,b)));
            const auto save=f;Field copy=f;Labels tags=g;
            double from_sweep=kernel.sweep(copy,tags,start,b,rng);
            chart_error=std::max(chart_error,std::abs(from_sweep-kernel.sign_mean(copy,tags,start,b)));
            for(int t=0;t<N;++t) {
                const int rel=(t+N-start)%N;
                if(rel>=b && tags[t]!=g[t]) throw std::logic_error("outside label moved");
                for(int r=0;r<V;++r) for(int dir=0;dir<4;++dir) {
                    int e=id(t*V+r,dir);
                    bool moved_link=(copy[e]!=save[e] || copy[e^1]!=save[e^1]);
                    if((rel>=b || (rel==0 && dir!=0)) && moved_link)
                        throw std::logic_error("fixed endpoint or exterior changed");
                    if(moved_link && dir)changed_space=true;
                    if(moved_link && !dir)changed_time=true;
                }
            }
            if(f!=save)throw std::logic_error("shared outer history changed");
        }
    }
    Random outer1(1400527),outer2(1400527);auto f1=box.initial(outer1,true),f2=box.initial(outer2,true);
    Labels g1(N),g2(N);
    for(int r=0;r<3;++r) {
        box.sweep(f1,g1,outer1);box.labels(f1,g1,outer1,false);
        const auto measurement=measure(kernel,box,f1,g1,r,40012991+r);
        if(!std::isfinite(measurement.front()))throw std::logic_error("nonfinite read");
        box.sweep(f2,g2,outer2);box.labels(f2,g2,outer2,false);
        if(f1!=f2 || g1!=g2)throw std::logic_error("inner update touched outer trajectory");
    }
    std::cout<<"action "<<actionerr<<" gauge "<<signerr<<" tag-integral replay "<<chart_error
             <<" frozen endpoints and exterior, wrapped arms, distinct outer streams ok\n";
    if(!changed_space || !changed_time || std::max({actionerr,signerr,chart_error})>1e-10)
        throw std::logic_error("conditional heat bath checks");
}
} // namespace mirror

int main(int argc,char** argv) {
    using namespace mirror;
    if(argc==2 && std::string(argv[1])=="--check"){self_check();return 0;}
    if(argc!=5)return 2;
    int warm=std::stoi(argv[1]),count=std::stoi(argv[2]),chain=std::stoi(argv[3]);
    auto seed=std::stoull(argv[4]);constexpr int stride=32,block=8;
    if(warm<0 || count<=0 || count%(stride*block) || chain<0 || chain>=8)return 2;
    Box box(N);Conditional kernel(box);Random outer(seed),origin(mix(seed+1618127));
    auto f=box.initial(outer,chain%2);Labels g(N);g.back()=chain%4;Output sum{};
    std::cout<<std::setprecision(16)<<"# N 8 L 2 beta "<<beta<<" warm "<<warm<<" count "<<count
             <<" chain "<<chain<<" seed "<<seed<<" hot "<<chain%2<<" stride 32 block 8 clones 4\n# sweep";
    for(auto m:lag)for(auto tag:{"U2","U3","U22","U32","U33"})std::cout<<" "<<tag<<"_"<<m;
    std::cout<<" plaq circle_integrated circle_draw left_minus_right2 left_minus_right3\n";
    for(int i=1;i<=warm+count;++i){
        box.sweep(f,g,outer);box.labels(f,g,outer,false);int t=i-warm;
        if(t<=0 || t%stride)continue;
        const int reference=int(N*origin.uniform());
        const auto row=measure(kernel,box,f,g,reference,mix(seed+39870113ULL*(t/stride)));
        for(size_t j=0;j<row.size();++j)sum[j]+=row[j];
        if(t%(stride*block))continue;
        std::cout<<t;for(auto& v:sum){std::cout<<" "<<v/block;v=0.;}std::cout<<"\n";
    }
}
