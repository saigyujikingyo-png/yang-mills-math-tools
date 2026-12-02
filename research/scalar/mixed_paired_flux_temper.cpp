// Six independent centre twists on a positive four-dimensional SU(2) Wilson torus.
#define main ym_flux_original_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main
#include <numeric>

namespace flux {
using Field = std::vector<Q>;
using Signs = std::array<int,6>;
using Six = std::array<double,6>;
using Word = std::array<int,4>;
constexpr int plane[4][4]={{-1,0,1,2},{0,-1,5,4},{1,5,-1,3},{2,4,3,-1}};
struct Path { int a,b,c,tag; };
struct Replica { Field links; Signs signs; Six sums; int walker; };

void put(Field& f,int e,const Q& q) { f[2*e]=q; f[2*e+1]=inverse(q); }
double trace(const Field& f,const Word& w) {
    return dot(mul(f[w[0]],f[w[1]]),mul(f[w[3]^1],f[w[2]^1]));
}
int redraw(Random& rng,double h) {
    double odds=std::exp(-2*std::abs(h));
    int best=(h<0?-1:1);
    return rng.uniform()<odds/(1+odds)?-best:best;
}
int pf_sign(int mask) {
    int result=1;
    for(int j=0;j<3;++j) if((mask&(1<<j))&&(mask&(1<<(j+3)))) result=-result;
    return result;
}
int twist_code(const Signs& signs) {
    int code=0;
    for(int j=0;j<6;++j) if(signs[j]<0) code|=(1<<j);
    return code;
}
std::pair<double,double> observables(const Six& u) {
    double f=1,eta=1;
    for(int j=0;j<6;++j) f*=(1+u[j])*.5;
    for(int j=0;j<3;++j) eta*=1-(1-u[j])*(1-u[j+3])*.5;
    return {f,eta};
}
double score(const Replica& r) {
    return std::inner_product(r.signs.begin(),r.signs.end(),r.sums.begin(),0.);
}

class Box {
    std::array<int,4> len, stride;
    int sites;
    std::vector<std::array<Path,6>> paths;
    std::array<std::vector<Word>,6> sheet;
    int move(int s,int d) const {
        return s+stride[d]*((s/stride[d])%len[d]==len[d]-1?1-len[d]:1);
    }
    static int edge(int site,int d){return 2*(4*site+d);}
    Q staple(const Field& f,int e,const std::array<double,7>& weights) const {
        Q s{};
        for(const auto& p:paths[e]){
            Q v=mul(mul(f[p.a],f[p.b]),f[p.c]);
            for(int k=0;k<4;++k)s[k]+=weights[p.tag+1]*v[k];
        }
        return s;
    }
public:
    Box(int l,int t):len{t,l,l,l},stride{l*l*l,1,l,l*l},sites(t*l*l*l),paths(4*sites){
        if(l<2||t<2)throw std::invalid_argument("rectangle has a length smaller than two");
        std::vector<int> count(4*sites);
        for(int s=0;s<sites;++s)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){
            const int si=move(s,i), sj=move(s,j);
            int tag=(si<s&&sj<s)?plane[i][j]:-1;
            Word w{edge(s,i),edge(si,j),edge(sj,i)^1,edge(s,j)^1};
            if(tag>=0)sheet[tag].push_back(w);
            for(int h=0;h<4;++h){
                int e=w[h]/2, a=w[(h+1)%4], b=w[(h+2)%4], c=w[(h+3)%4];
                paths[e].at(count[e]++)=(w[h]&1)?Path{a,b,c,tag}:Path{c^1,b^1,a^1,tag};
            }
        }
        for(int n:count)if(n!=6)throw std::logic_error("wrong staple degree");
        for(int i=0;i<6;++i)if(int(sheet[i].size())!=(i<3?l*l:l*t))
            throw std::logic_error("wrong dual sheet area");
    }
    Field initial(Random& rng,bool hot) const {
        Field f(2*paths.size());
        for(int e=0;e<int(paths.size());++e)put(f,e,hot?rng.haar():identity);
        return f;
    }
    Six sums(const Field& f) const {
        Six result{};
        for(int j=0;j<6;++j)for(const auto& w:sheet[j])result[j]+=trace(f,w);
        return result;
    }
    void sweep(Replica& r,double lambda,double beta,Random& rng) const {
        std::array<double,7> w{1};
        for(int j=0;j<6;++j)w[j+1]=lambda*r.signs[j];
        for(int e=0;e<int(paths.size());++e){
            Q s=staple(r.links,e,w);
            double norm=std::sqrt(dot(s,s));
            if(norm<1e-14)put(r.links,e,rng.haar());
            else{for(double& c:s)c/=norm;put(r.links,e,mul(s,rng.central(beta*norm)));}
        }
        r.sums=sums(r.links);
    }
    void check() const {
        Random rng(295827);
        auto f=initial(rng,true), fresh=initial(rng,true), gauged=f;
        std::vector<Q> g(sites);for(auto& q:g)q=rng.haar();
        for(int s=0;s<sites;++s)for(int i=0;i<4;++i)
            put(gauged,4*s+i,mul(mul(g[s],f[edge(s,i)]),inverse(g[move(s,i)])));
        const Six direct=sums(f), changed=sums(gauged);
        double error=0;
        for(int j=0;j<6;++j)error=std::max(error,std::abs(direct[j]-changed[j]));
        // Independently traverse physical coordinates, opposite face order and all single-link replacements.
        std::array<double,7> w{1,-.7,.7,-.7,.7,.7,-.7};
        Six other{};std::vector<double> delta(paths.size());
        auto site=[this](std::array<int,4> u){return u[1]+len[1]*(u[2]+len[2]*(u[3]+len[3]*u[0]));};
        constexpr int pairs[6][2]={{0,1},{0,2},{0,3},{2,3},{1,3},{1,2}};
        for(int tim=0;tim<len[0];++tim)for(int x=0;x<len[1];++x)for(int y=0;y<len[2];++y)for(int z=0;z<len[3];++z){
            std::array<int,4> u{tim,x,y,z};
            for(int q=0;q<6;++q){
                int a=pairs[q][1],b=pairs[q][0];
                auto ua=u,ub=u; ua[a]=(u[a]+1)%len[a];ub[b]=(u[b]+1)%len[b];
                Word word{edge(site(u),a),edge(site(ua),b),edge(site(ub),a)^1,edge(site(u),b)^1};
                int tag=(u[a]==len[a]-1&&u[b]==len[b]-1)?q:-1;
                Q total=identity;for(int h:word)total=mul(total,f[h]);
                if(tag>=0)other[tag]+=total[0];
                for(int h:word){
                    int e=h/2;Q old=f[2*e];put(f,e,fresh[2*e]);
                    delta[e]+=w[tag+1]*(trace(f,word)-total[0]);put(f,e,old);
                }
            }
        }
        for(int i=0;i<6;++i)error=std::max(error,std::abs(other[i]-direct[i]));
        for(int e=0;e<int(paths.size());++e){
            Q h=staple(f,e,w);
            error=std::max(error,std::abs(delta[e]-dot(h,fresh[2*e])+dot(h,f[2*e])));
        }
        for(double lambda:{0.,.37,1.}){
            Six u{};for(int i=0;i<6;++i)u[i]=std::tanh(2.299188*lambda*direct[i]);
            const auto [f0,eta]=observables(u);
            double norm=0,both=0,allplus=0;
            for(int code=0;code<64;++code){
                double q=1;
                for(int j=0;j<6;++j)q*=.5*(1+((code>>j)&1?-1:1)*u[j]);
                norm+=q;both+=q*pf_sign(code);if(code==0)allplus=q;
            }
            error=std::max({error,std::abs(norm-1),std::abs(both-eta),std::abs(allplus-f0)});
        }
        if(error>2e-9)throw std::logic_error("Wilson twist cross-check failed");
        std::cout<<"check L "<<len[1]<<" T "<<len[0]<<" links "<<paths.size()<<" temporal_sheet "<<sheet[0].size()
                 <<" magnetic_sheet "<<sheet[3].size()<<" maximum_error "<<error<<"\n";
    }
};
}

int main(int argc,char** argv){
    using namespace flux;
    if(argc==4&&std::string(argv[1])=="--check"){Box(std::stoi(argv[2]),std::stoi(argv[3])).check();return 0;}
    if(argc!=10){std::cerr<<"L T beta windows warm measured stride seed hot\n";return 2;}
    int l=std::stoi(argv[1]),t=std::stoi(argv[2]),k=std::stoi(argv[4]),warm=std::stoi(argv[5]);
    int count=std::stoi(argv[6]),stride=std::stoi(argv[7]),hot=std::stoi(argv[9]);
    double beta=std::stod(argv[3]);auto seed=std::stoull(argv[8]);
    if(k<2||warm<0||count<1||stride<1||count%stride||(hot!=0&&hot!=1)||!std::isfinite(beta)||beta<0)return 2;
    Box box(l,t);Random rng(seed);std::vector<Replica> replicas;
    std::vector<double> lambda(k);std::vector<int> phase(k),trips(k),accept(k-1),attempt(k-1);
    for(int j=0;j<k;++j){
        Signs signs{};for(int& value:signs)value=hot?redraw(rng,0):1;
        auto links=box.initial(rng,hot);auto sums=box.sums(links);
        replicas.push_back({std::move(links),signs,sums,j});lambda[j]=double(j)/(k-1);
    }
    auto visit=[&](){
        int low=replicas.front().walker,high=replicas.back().walker;
        if(phase[low]==2)++trips[low];phase[low]=1;if(phase[high]==1)phase[high]=2;
    };
    std::cout<<std::setprecision(15)<<"# L "<<l<<" T "<<t<<" beta "<<beta<<" K "<<k<<" warm "<<warm
             <<" measured "<<count<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<" six_twists 1\n";
    std::cout<<"# columns sweep code u01 u02 u03 u23 u13 u12 rb_f rb_eta walker0 walker1\n";
    for(int step=1;step<=warm+count;++step){
        if(step==warm+1)visit();
        for(int j=0;j<k;++j){
            auto& r=replicas[j];box.sweep(r,lambda[j],beta,rng);
            for(int h=0;h<6;++h)r.signs[h]=redraw(rng,beta*lambda[j]*r.sums[h]);
        }
        for(int j=step%2;j+1<k;j+=2){
            double logratio=beta*(lambda[j+1]-lambda[j])*(score(replicas[j])-score(replicas[j+1]));
            if(step>warm)++attempt[j];
            if(std::log(rng.uniform())<logratio){
                std::swap(replicas[j],replicas[j+1]);if(step>warm)++accept[j];
            }
        }
        auto& end=replicas.back();
        for(int h=0;h<6;++h)end.signs[h]=redraw(rng,beta*end.sums[h]);
        if(step<=warm)continue;visit();if((step-warm)%stride)continue;
        Six u{};for(int h=0;h<6;++h)u[h]=std::tanh(beta*end.sums[h]);
        auto [f,eta]=observables(u);
        std::cout<<step-warm<<" "<<twist_code(end.signs);for(double v:u)std::cout<<" "<<v;
        std::cout<<" "<<f<<" "<<eta<<" "<<replicas.front().walker<<" "<<end.walker<<"\n";
    }
    std::cout<<"# swaps";for(int j=0;j<k-1;++j)std::cout<<" "<<accept[j]<<"/"<<attempt[j];std::cout<<"\n";
    std::cout<<"# roundtrips";for(int x:trips)std::cout<<" "<<x;std::cout<<"\n";
    return 0;
}
