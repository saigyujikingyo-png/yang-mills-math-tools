// Positive Wilson center-twist sum on one four-torus. Only the three seam sheets are tempered.
#define main ym_center_original_slab_main
#include "../slabs/heatbath.cpp"
#undef main
#include <numeric>

namespace center_temper {
using Field = std::vector<Q>;
using Signs = std::array<int,3>;
using Triple = std::array<double,3>;
using Word = std::array<int,4>;
struct Path { int a,b,c,plane; };
struct Paths { std::array<Path,6> term{}; int count=0; };
struct Replica { Field field; Signs signs; Triple sums{}; int id; };

void install(Field& f,int e,const Q& q) { f[2*e]=q; f[2*e+1]=inverse(q); }
double face(const Field& f,const Word& q) {
    return dot(mul(f[q[0]],f[q[1]]),mul(f[q[3]^1],f[q[2]^1]));
}
double coefficient(int plane,double lambda,const Signs& signs) {
    return plane<0 ? 1.0 : lambda*signs[plane];
}
double score(const Replica& r,double beta) {
    return beta*(r.sums[0]*r.signs[0]+r.sums[1]*r.signs[1]+r.sums[2]*r.signs[2]);
}
int sign_draw(Random& random,double h) {
    double odds=std::exp(-2*std::abs(h));
    int preferred=h<0?-1:1;
    return random.uniform()<odds/(1+odds) ? -preferred : preferred;
}
std::array<double,7> moments(double x,double y,double z) {
    return {x,y,z,x*y,x*z,y*z,x*y*z};
}

class Box {
    int l,t,v,sites;
    std::vector<Paths> tables;
    std::array<std::vector<Word>,3> sheets;
    static int edge(int s,int mu) {return 2*(4*s+mu);}
    int forward(int s,int mu) const {
        int stride=mu==0?v:(mu==1?1:(mu==2?l:l*l));
        int size=mu==0?t:l;
        return s+stride*((s/stride)%size==size-1?1-size:1);
    }
    void add(const Word& w,int plane) {
        if(plane>=0)sheets[plane].push_back(w);
        for(int j=0;j<4;++j){
            auto& ts=tables[w[j]/2];
            if(ts.count>=6)throw std::logic_error("too many incident faces");
            int a=w[(j+1)%4],b=w[(j+2)%4],c=w[(j+3)%4];
            ts.term[ts.count++]=(w[j]&1)?Path{a,b,c,plane}:Path{c^1,b^1,a^1,plane};
        }
    }
    Q staple(const Field& f,int e,const std::array<double,4>& weights) const {
        Q h{};
        for(const auto& p:tables[e].term){
            const auto q=mul(mul(f[p.a],f[p.b]),f[p.c]);
            double w=weights[p.plane+1];
            for(int d=0;d<4;++d)h[d]+=w*q[d];
        }
        return h;
    }
    template<class F> void independent_faces(F consume) const {
        const std::array<int,4> sizes{t,l,l,l};
        auto site=[this](const std::array<int,4>& u){return u[1]+l*(u[2]+l*(u[3]+l*u[0]));};
        for(int x=0;x<l;++x)for(int y=0;y<l;++y)for(int z=0;z<l;++z)for(int time=0;time<t;++time){
            std::array<int,4> u{time,x,y,z};
            for(int i=1;i<4;++i)for(int j=0;j<i;++j){
                auto plus_i=u,plus_j=u;
                plus_i[i]=(u[i]+1)%sizes[i];plus_j[j]=(u[j]+1)%sizes[j];
                Word w{edge(site(u),i),edge(site(plus_i),j),edge(site(plus_j),i)^1,edge(site(u),j)^1};
                int tag=(j==0&&time==t-1&&u[i]==l-1)?i-1:-1;
                consume(w,tag);
            }
        }
    }
public:
    Box(int space,int period):l(space),t(period),v(l*l*l),sites(v*t),tables(4*sites) {
        if(l<2||t<2)throw std::invalid_argument("L,T must be at least 2");
        for(int s=0;s<sites;++s)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){
            int next_i=forward(s,i),next_j=forward(s,j);
            int plane=i==0&&s/v==t-1&&next_j<s?j-1:-1;
            add({edge(s,i),edge(next_i,j),edge(next_j,i)^1,edge(s,j)^1},plane);
        }
        for(const auto& p:tables)if(p.count!=6)throw std::logic_error("incomplete periodic geometry");
        for(const auto& sheet:sheets)if(int(sheet.size())!=l*l)throw std::logic_error("incorrect twist area");
    }
    Field initial(Random& rng,bool hot)const {
        Field f(2*tables.size());
        for(int e=0;e<int(tables.size());++e)install(f,e,hot?rng.haar():identity);
        return f;
    }
    Triple sums(const Field& f)const {
        Triple s{};for(int i=0;i<3;++i)for(const auto& p:sheets[i])s[i]+=face(f,p);
        return s;
    }
    double ordinary_action(const Field& f)const {
        double sum=0;
        independent_faces([&](const Word& w,int){sum+=face(f,w);});
        return sum;
    }
    // With no center twist, carry the full action through every local update.
    double ordinary_sweep(Field& f,double beta,Random& rng)const {
        double change=0;
        for(int e=0;e<int(tables.size());++e){
            Q h=staple(f,e,{1,1,1,1});
            double norm=std::sqrt(dot(h,h));
            Q next=norm>0 ? mul(h,rng.central(beta*norm)) : rng.haar();
            if(norm>0)for(auto& c:next)c/=norm;
            change+=dot(h,next)-dot(h,f[2*e]);
            install(f,e,next);
        }
        return change;
    }
    // Three divergence averages, followed by one sixth of each beta derivative.
    std::array<double,6> ordinary_ward(const Field& f,double beta)const {
        std::array<double,6> totals{};
        for(int e=0;e<int(tables.size());++e){
            auto h=staple(f,e,{1,1,1,1});
            double u=dot(f[2*e],h)/6, transverse=dot(h,h)/36-u*u;
            double d=6*beta*transverse-3*u;
            totals[0]+=d; totals[1]+=transverse+u*d; totals[2]+=2*u*transverse+u*u*d;
            totals[3]+=transverse; totals[4]+=u*transverse; totals[5]+=u*u*transverse;
        }
        for(double& entry:totals)entry/=tables.size();
        return totals;
    }
    void sweep(Replica& r,double lambda,double beta,Random& rng)const {
        std::array<double,4> weights{1,lambda*r.signs[0],lambda*r.signs[1],lambda*r.signs[2]};
        for(int e=0;e<int(tables.size());++e){
            Q h=staple(r.field,e,weights);double norm=std::sqrt(dot(h,h));
            if(norm<1e-14)install(r.field,e,rng.haar());
            else{
                for(double& c:h)c/=norm;
                install(r.field,e,mul(h,rng.central(beta*norm)));
            }
        }
        r.sums=sums(r.field);
    }
    void check()const {
        Random rng(80702310);
        auto f=initial(rng,true),fresh=initial(rng,true),gauge=f;
        std::vector<Q> gauges(sites);for(auto& q:gauges)q=rng.haar();
        for(int s=0;s<sites;++s)for(int i=0;i<4;++i)
            install(gauge,4*s+i,mul(mul(gauges[s],f[edge(s,i)]),inverse(gauges[forward(s,i)])));
        auto measured=sums(f),transformed=sums(gauge);
        double error=0,beta=2.510363;
        for(int i=0;i<3;++i)error=std::max(error,std::abs(measured[i]-transformed[i]));
        const Signs signs{-1,1,-1};
        for(double lambda:{0.,.37,1.}){
            std::vector<double> deltas(tables.size());
            std::array<int,4> counts{};Triple spatial_read{};double total=0,unchanged=0,direct_twist=0;
            independent_faces([&](const Word& w,int tag){
                ++counts[tag+1];Q q=identity;for(int a:w)q=mul(q,f[a]);double base=q[0];
                error=std::max(error,std::abs(base-face(f,w)));
                double weight=coefficient(tag,lambda,signs);
                total+=weight*base;
                if(tag>=0)spatial_read[tag]+=base;else unchanged+=base;
                Q seam=identity;
                for(int j=0;j<4;++j){
                    auto link=f[w[j]];
                    // For the independent space-then-time face, this is the translated upper spatial edge.
                    if(tag>=0&&j==2&&signs[tag]<0)for(double& c:link)c=-c;
                    seam=mul(seam,link);
                }
                direct_twist+=seam[0];
                for(int j=0;j<4;++j){
                    int e=w[j]/2;auto before=f[2*e];install(f,e,fresh[2*e]);
                    deltas[e]+=weight*(face(f,w)-base);install(f,e,before);
                }
            });
            for(int i=0;i<3;++i){
                if(counts[i+1]!=l*l)throw std::logic_error("independent face count");
                error=std::max(error,std::abs(measured[i]-spatial_read[i]));
            }
            if(std::accumulate(counts.begin(),counts.end(),0)!=6*sites)throw std::logic_error("wrong total face count");
            auto pred=unchanged+lambda*(signs[0]*measured[0]+signs[1]*measured[1]+signs[2]*measured[2]);
            error=std::max(error,std::abs(total-pred));
            if(lambda==1)error=std::max(error,std::abs(total-direct_twist));
            std::array<double,4> weights{1,lambda*signs[0],lambda*signs[1],lambda*signs[2]};
            for(int e=0;e<int(tables.size());++e){
                auto h=staple(f,e,weights);
                error=std::max(error,std::abs(deltas[e]-dot(h,fresh[2*e])+dot(h,f[2*e])));
            }
            auto expected=moments(std::tanh(beta*lambda*measured[0]),std::tanh(beta*lambda*measured[1]),
                                  std::tanh(beta*lambda*measured[2]));
            std::array<double,7> weighted{};double sum=0;
            for(int x:{-1,1})for(int y:{-1,1})for(int z:{-1,1}){
                double w=std::exp(beta*lambda*(x*measured[0]+y*measured[1]+z*measured[2]
                        -std::abs(measured[0])-std::abs(measured[1])-std::abs(measured[2])));
                const auto raw=moments(x,y,z);sum+=w;
                for(int i=0;i<7;++i)weighted[i]+=w*raw[i];
            }
            for(int i=0;i<7;++i)error=std::max(error,std::abs(weighted[i]/sum-expected[i]));
        }
        if(error>3e-9)throw std::logic_error("single center torus cross-check failed");
        std::cout<<"check L "<<l<<" T "<<t<<" faces "<<6*sites<<" per_sheet "<<l*l
                 <<" all_links "<<tables.size()<<" maximum_error "<<std::setprecision(12)<<error<<"\n";
    }
};
}

#ifndef YM_CENTER_TEMPER_NO_MAIN
int main(int argc,char** argv) {
    using namespace center_temper;
    if(argc==4&&std::string(argv[1])=="--check"){Box(std::stoi(argv[2]),std::stoi(argv[3])).check();return 0;}
    if(argc!=10&&argc!=11){std::cerr<<"L T beta windows warm sweeps stride seed hot [block]\n";return 2;}
    int l=std::stoi(argv[1]),period=std::stoi(argv[2]),windows=std::stoi(argv[4]),warm=std::stoi(argv[5]),
        count=std::stoi(argv[6]),stride=std::stoi(argv[7]),hot=std::stoi(argv[9]),block=argc==11?std::stoi(argv[10]):1;
    double beta=std::stod(argv[3]);auto seed=std::stoull(argv[8]);
    if(l<2||period<2||!std::isfinite(beta)||beta<0||windows<2||warm<0||count<1||stride<1||block<1||
       count%stride||(count/stride)%block||(hot!=0&&hot!=1))return 2;
    Box box(l,period);Random rng(seed);std::vector<Replica> reps;
    std::vector<int> accept(windows-1),attempt(windows-1),phase(windows),trips(windows);
    std::vector<Signs> flips(windows);std::vector<double> lambda(windows);
    for(int w=0;w<windows;++w){
        Signs signs{1,1,1};if(hot)for(auto& s:signs)s=sign_draw(rng,0);
        reps.push_back({box.initial(rng,hot!=0),signs,{},w});lambda[w]=double(w)/(windows-1);
    }
    std::cout<<std::setprecision(15)<<"# L "<<l<<" T "<<period<<" beta "<<beta<<" K "<<windows<<" warm "<<warm
             <<" measured "<<count<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<" block "<<block<<"\n";
    std::cout<<"# columns sweep zx zy zz rbx rby rbz rbxy rbxz rbyz rbxyz walker0 walker1\n";
    std::array<double,7> raws{},rbs{};int accumulated=0;
    auto visit=[&](){
        int low=reps.front().id, high=reps.back().id;
        if(phase[low]==2)++trips[low];
        phase[low]=1;if(phase[high]==1)phase[high]=2;
    };
    for(int step=1;step<=warm+count;++step){
        if(step==warm+1)visit();
        for(int w=0;w<windows;++w){
            auto& r=reps[w];box.sweep(r,lambda[w],beta,rng);
            for(int i=0;i<3;++i){
                int prior=r.signs[i];r.signs[i]=sign_draw(rng,beta*lambda[w]*r.sums[i]);
                if(step>warm&&r.signs[i]!=prior)++flips[w][i];
            }
        }
        for(int w=step%2;w+1<windows;w+=2){
            if(step>warm)++attempt[w];
            double logratio=(lambda[w+1]-lambda[w])*(score(reps[w],beta)-score(reps[w+1],beta));
            if(std::log(rng.uniform())<logratio){
                std::swap(reps[w],reps[w+1]);if(step>warm)++accept[w];
            }
        }
        auto& end=reps.back();
        for(int i=0;i<3;++i)end.signs[i]=sign_draw(rng,beta*end.sums[i]);
        if(step<=warm)continue;
        visit();
        if((step-warm)%stride)continue;
        auto raw=moments(end.signs[0],end.signs[1],end.signs[2]);
        auto rb=moments(std::tanh(beta*end.sums[0]),std::tanh(beta*end.sums[1]),std::tanh(beta*end.sums[2]));
        for(int i=0;i<7;++i){raws[i]+=raw[i];rbs[i]+=rb[i];}
        if(++accumulated!=block)continue;
        std::cout<<step-warm;for(int i=0;i<3;++i)std::cout<<" "<<raws[i]/block;
        for(double x:rbs)std::cout<<" "<<x/block;
        std::cout<<" "<<reps.front().id<<" "<<end.id<<"\n";
        if(block>1){
            std::cout<<"# rawjoint "<<step-warm;for(int i=3;i<7;++i)std::cout<<" "<<raws[i]/block;std::cout<<"\n";
        }
        raws.fill(0);rbs.fill(0);accumulated=0;
    }
    std::cout<<"# swaps";for(int w=0;w<windows-1;++w)std::cout<<" "<<accept[w]<<"/"<<attempt[w];std::cout<<"\n";
    std::cout<<"# roundtrips";for(int val:trips)std::cout<<" "<<val;std::cout<<"\n";
    for(int w=0;w<windows;++w)std::cout<<"# signflips "<<w<<" "<<flips[w][0]<<" "<<flips[w][1]<<" "<<flips[w][2]<<"\n";
}
#endif
