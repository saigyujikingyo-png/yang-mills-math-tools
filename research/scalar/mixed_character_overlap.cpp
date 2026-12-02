// Spatial-translation projected SU(2) Wilson circle with an independently
// switchable temporal seam on every layer. The spatial period is two.
#define main original_overlap_slab_main
#include "../slabs/heatbath.cpp"
#undef main
#include <numeric>

namespace chars {
constexpr int V=8;
constexpr double beta=2.299188;
using Labels=std::vector<int>;
using Field=std::vector<Q>;
using Quad=std::array<double,4>;
using Rows=std::array<double,20>;
using Triple=std::array<int,3>;
using Paths=std::array<Triple,6>;
using Lines=std::array<Q,V>;
constexpr const char* columns="A Q L S rare rareQ plaq raw_sign draw_A z00 z10 z01 z11 rb00 rb10 rb01 rb11 tilt tilt_A tilt2";
int id(int at,int mu){return 2*(4*at+mu);}
void set(Field& f,int e,const Q& v){f[e]=v;f[e^1]=inverse(v);}
int moved(int r,int mu){return r^(1<<(mu-1));}
int character(int g,int mask=3){return __builtin_parity(unsigned(g&mask))?-1:1;}

struct Chart {
    std::array<Lines,4> transport;
    Lines canonical;
    Quad action{},prob{};
};
class Box {
    int n;
    double coupling;
    std::vector<std::array<Paths,16>> staples;
    int head(int at,int mu,const Labels& g)const{
        const int t=at/V,r=at%V;
        return mu?t*V+moved(r,mu):((t+1)%n)*V+(r^g[t]);
    }
    int tail(int at,int mu,const Labels& g)const{
        int t=at/V,r=at%V,prev=(t+n-1)%n;
        return mu?t*V+moved(r,mu):prev*V+(r^g[prev]);
    }
    Q staple(const Field& f,int link,int k)const{
        Q sum{};for(const auto& p:staples[link][k]){
            Q q=mul(mul(f[p[0]],f[p[1]]),f[p[2]]);for(int j=0;j<4;++j)sum[j]+=q[j];
        }
        return sum;
    }
public:
    explicit Box(int nt,double bare_coupling=beta):n(nt),coupling(bare_coupling),staples(4*V*nt){
        if(n!=4 && n!=8)throw std::invalid_argument("period");
        for(int t=0;t<n;++t)for(int prev=0;prev<4;++prev)for(int cur=0;cur<4;++cur){
            Labels g(n);g[t]=cur;g[(t+n-1)%n]=prev;
            for(int r=0;r<V;++r)for(int mu=0;mu<4;++mu){
                int a=t*V+r,k=0;auto& s=staples[4*a+mu][4*prev+cur];
                for(int nu=0;nu<4;++nu)if(mu!=nu){
                    int back=tail(a,nu,g);
                    s[k++]={id(a,nu),id(head(a,nu,g),mu),id(head(a,mu,g),nu)^1};
                    s[k++]={id(back,nu)^1,id(back,mu),id(head(back,mu,g),nu)};
                }
            }
        }
    }
    Field initial(Random& rng,bool hot)const{
        Field f(8*n*V);for(int e=0;e<int(f.size());e+=2)set(f,e,hot?rng.haar():identity);
        return f;
    }
    void sweep(Field& f,const Labels& g,Random& rng)const{
        for(int t=0;t<n;++t){
            int k=4*g[(t+n-1)%n]+g[t];
            for(int rr=0;rr<4*V;++rr){
                int e=4*t*V+rr;Q h=staple(f,e,k);double r=std::sqrt(dot(h,h));
                if(r==0.)set(f,2*e,rng.haar());
                else{for(auto& x:h)x/=r;set(f,2*e,mul(h,rng.central(coupling*r)));}
            }
        }
    }
    double action(const Field& f,const Labels& g)const{
        double sum=0;
        for(int a=0;a<n*V;++a)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){
            auto x=mul(f[id(a,i)],f[id(head(a,i,g),j)]);
            auto y=mul(f[id(a,j)],f[id(head(a,j,g),i)]);
            sum+=dot(x,y);
        }
        return sum;
    }
    Chart chart(const Field& f,int t,int current)const{
        Chart cache;int top=(t+1)%n;
        for(int r=0;r<V;++r){
            int a=top*V+r;
            cache.transport[0][r]=identity;
            cache.transport[1][r]=f[id(a,1)];
            cache.transport[2][r]=f[id(a,2)];
            cache.transport[3][r]=mul(f[id(a,2)],f[id(top*V+(r^2),1)]);
            cache.canonical[r]=mul(f[id(t*V+r,0)],inverse(cache.transport[current][r]));
        }
        for(int g=0;g<4;++g){
            Lines H;for(int r=0;r<V;++r)H[r]=mul(cache.canonical[r],cache.transport[g][r]);
            for(int r=0;r<V;++r)for(int mu=1;mu<=3;++mu){
                auto a=mul(H[r],f[id(top*V+(r^g),mu)]);
                auto b=mul(f[id(t*V+r,mu)],H[moved(r,mu)]);
                cache.action[g]+=dot(a,b);
            }
        }
        const double mx=*std::max_element(cache.action.begin(),cache.action.end());
        double z=0.;for(int g=0;g<4;++g)z+=(cache.prob[g]=std::exp(coupling*(cache.action[g]-mx)));
        for(auto& p:cache.prob)p/=z;
        return cache;
    }
    void install(Field& f,Labels& g,int t,const Chart& c,int candidate)const{
        for(int r=0;r<V;++r)set(f,id(t*V+r,0),mul(c.canonical[r],c.transport[candidate][r]));
        g[t]=candidate;
    }
    Rows labels(Field& f,Labels& g,Random& rng,bool measured)const{
        double asum=0.,prodA=1.,prodAbs=1.,draw=0.;Quad Fourier{1.,1.,1.,1.};int total=0;
        for(int t=0;t<n;++t){
            const Chart c=chart(f,t,g[t]);double u=rng.uniform();int h=0;
            while(h<3&&u>=c.prob[h]){u-=c.prob[h];++h;}
            install(f,g,t,c,h);total^=h;
            if(!measured)continue;
            double a=0.;Quad ph{};for(int j=0;j<4;++j){
                a+=std::min(c.prob[j],c.prob[j^1]);
                for(int k=0;k<4;++k)ph[k]+=character(j,k)*c.prob[j];
            }
            draw+=std::min(1.,c.prob[h^1]/c.prob[h]);
            asum+=a;prodA*=1.-a;prodAbs*=std::abs(ph[3]);
            for(int k=1;k<4;++k)Fourier[k]*=ph[k];
        }
        Rows out{};if(!measured)return out;
        const double av=asum/n,v=std::exp(-.5*asum);
        out={av,prodA,prodAbs,Fourier[3],double(av<.1),prodA*(av<.1),
             action(f,g)/(6*V*n),double(character(total)),draw/n,0,0,0,0,0,0,0,0,v,v*av,v*v};
        out[9+total]=1.;
        for(int t=0;t<4;++t)for(int k=0;k<4;++k)out[13+t]+=.25*character(t,k)*Fourier[k];
        if(prodAbs>prodA+2e-13||std::abs(out[3])>prodAbs+2e-13||prodA>v+2e-13)
            throw std::logic_error("pathwise contraction");
        return out;
    }
    void check(Random& rng)const{
        double actionerr=0.,gaugeerr=0.,inverseerr=0.,fouriererr=0.;
        for(int w=0;w<4;++w){
            auto f=initial(rng,true);Labels gs(n);
            for(int t=0;t<n-1;++t)gs[t]=(3*t+2*w)%4;
            gs.back()=std::accumulate(gs.begin(),gs.end()-1,w,std::bit_xor<int>());
            auto tf=f,sg=f;std::vector<Q> gauge(n*V);for(auto& u:gauge)u=rng.haar();
            Labels single(n);single.back()=w;int translation=0;
            for(int t=0;t<n;++t){
                for(int r=0;r<V;++r)for(int mu=0;mu<4;++mu){
                    int a=t*V+r,e=id(a,mu);
                    set(tf,e,mul(mul(gauge[a],f[e]),inverse(gauge[head(a,mu,gs)])));
                    set(sg,e,f[id(t*V+(r^translation),mu)]);
                }
                translation^=gs[t];
            }
            double base=action(f,gs);
            gaugeerr=std::max({gaugeerr,std::abs(base-action(tf,gs)),std::abs(base-action(sg,single))});
            for(int e=0;e<4*n*V;++e){
                int t=e/(4*V),k=4*gs[(t+n-1)%n]+gs[t];auto old=f[2*e],fresh=rng.haar(),p=staple(f,e,k);
                set(f,2*e,fresh);
                actionerr=std::max(actionerr,std::abs(action(f,gs)-base-dot(p,fresh)+dot(p,old)));
                set(f,2*e,old);
            }
            Quad distribution{1,0,0,0},fourier{1,1,1,1};std::vector<Quad> odds(n);
            for(int t=0;t<n;++t){
                auto p=chart(f,t,gs[t]),gp=chart(tf,t,gs[t]);odds[t]=p.prob;
                for(int h=0;h<4;++h){
                    gaugeerr=std::max(gaugeerr,std::abs(p.action[h]-gp.action[h]));
                    auto changed=f;Labels g=gs;install(changed,g,t,p,h);
                    actionerr=std::max(actionerr,std::abs(action(changed,g)-base-(p.action[h]-p.action[gs[t]])));
                    auto back=chart(changed,t,h);install(changed,g,t,back,gs[t]);
                    for(size_t i=0;i<f.size();++i)for(int j=0;j<4;++j)
                        inverseerr=std::max(inverseerr,std::abs(f[i][j]-changed[i][j]));
                }
                Quad next{};
                for(int j=0;j<4;++j)for(int h=0;h<4;++h)next[j^h]+=distribution[j]*p.prob[h];
                distribution=next;
                for(int k=0;k<4;++k){
                    double ct=0.;for(int h=0;h<4;++h)ct+=character(h,k)*p.prob[h];
                    fourier[k]*=ct;
                }
            }
            Quad enumeration{};
            for(int tuple=0;tuple<(1<<(2*n));++tuple){
                int ty=0;double weight=1.;for(int t=0;t<n;++t){int g=(tuple>>(2*t))&3;ty^=g;weight*=odds[t][g];}
                enumeration[ty]+=weight;
            }
            for(int h=0;h<4;++h){
                double weight=0.;for(int k=0;k<4;++k)weight+=.25*character(h,k)*fourier[k];
                fouriererr=std::max({fouriererr,std::abs(distribution[h]-weight),std::abs(weight-enumeration[h])});
            }
        }
        std::cout<<"N "<<n<<" all four totals: action "<<actionerr<<" gauge and single seam "<<gaugeerr
                 <<" inverse "<<inverseerr<<" full label enumeration "<<fouriererr<<"\n";
        if(std::max({actionerr,gaugeerr,inverseerr,fouriererr})>3e-10)throw std::logic_error("geometry checks");
    }
};
}
#ifndef YM_PROJECTED_WILSON_NO_MAIN
int main(int argc,char** argv){
    using namespace chars;
    if(argc==2&&std::string(argv[1])=="--check"){Random rng(671216999);for(int n:{4,8})Box(n).check(rng);return 0;}
    if(argc!=6)return 2;
    int n=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),chain=std::stoi(argv[4]);
    auto seed=std::stoull(argv[5]);constexpr int stride=8,block=16;
    if(chain<0||chain>=8||warm<0||count<=0||count%(stride*block))return 2;
    Box box(n);Random rng(seed);auto f=box.initial(rng,seed%2);Labels gs(n);gs.back()=chain%4;Rows sum{};
    std::array<std::array<long long,4>,4> transitions{};int prev=gs.back();
    std::cout<<std::setprecision(16)<<"# L 2 N "<<n<<" beta "<<beta<<" warm "<<warm<<" count "<<count
        <<" stride "<<stride<<" block "<<block<<" chain "<<chain<<" seed "<<seed<<" hot "<<seed%2<<"\n# sweep "<<columns<<"\n";
    for(int i=1;i<=warm+count;++i){
        box.sweep(f,gs,rng);int t=i-warm;bool measured=t>0&&t%stride==0;
        auto r=box.labels(f,gs,rng,measured);int total=std::accumulate(gs.begin(),gs.end(),0,std::bit_xor<int>());
        if(t>0)++transitions[prev][total];prev=total;
        if(!measured)continue;for(size_t j=0;j<r.size();++j)sum[j]+=r[j];
        if(t%(stride*block))continue;std::cout<<t;for(double& x:sum){std::cout<<' '<<x/block;x=0.;}std::cout<<'\n';
    }
    std::cout<<"# transitions";for(const auto& row:transitions)for(auto j:row)std::cout<<' '<<j;std::cout<<'\n';
}
#endif
