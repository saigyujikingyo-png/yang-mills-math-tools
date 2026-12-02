// Two mirror pairs and five positive, shifted Wilson tori of order five.
#include <numeric>
#define YM_ODD_WILSON_LIBRARY
#include "mixed_odd_wilson.cpp"

namespace five {
constexpr int L=5,V=125,sites=625;
constexpr double beta=2.299188;
constexpr std::array<std::array<int,2>,5> wraps{{{0,0},{1,0},{2,0},{1,1},{2,1}}};
constexpr std::array<int,5> sigma{1,-1,1,1,-1},counts{96,56,8,32,4};
using Field=slice::Fields;
using Row=std::array<double,6>;
int mod(int x){return slice::mod(x,L);}
int q(int x,int y){return mod(x)+L*mod(y);}
int edge(int at,int dir){return 2*(4*at+dir);}
int translated(int r,int dx,int dy){return q(r%L+dx,r/L%L+dy)+L*L*(r/(L*L));}
int neighbor(int at,int dir){
    int step=dir==1?1:dir==2?L:L*L;
    return at+step*((at/step)%L==L-1?1-L:1);
}

class Wilson {
    std::array<slice::Paths,4*sites> staples{};
    std::vector<slice::Loop4> faces;
public:
    std::array<std::array<int,4>,sites> next{};
    explicit Wilson(int kind){
        auto w=wraps.at(kind);
        for(int a=0;a<sites;++a){
            next[a][0]=a+V<sites?a+V:translated(a%V,w[0],w[1]);
            for(int dir=1;dir<4;++dir)next[a][dir]=neighbor(a,dir);
        }
        for(int a=0;a<sites;++a)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){
            if(next[next[a][i]][j]!=next[next[a][j]][i])throw std::logic_error("open face");
            slice::Loop4 f{edge(a,i),edge(next[a][i],j),edge(next[a][j],i)^1,edge(a,j)^1};
            faces.push_back(f);
            for(int k=0;k<4;++k){
                auto& p=staples[f[k]/2];int b=f[(k+1)%4],c=f[(k+2)%4],d=f[(k+3)%4];
                if(p.count>=6)throw std::logic_error("extra staple");
                p.rest[p.count++]=f[k]%2?std::array<int,3>{b,c,d}:std::array<int,3>{d^1,c^1,b^1};
            }
        }
        for(auto& p:staples)if(p.count!=6)throw std::logic_error("incomplete Wilson action");
    }
    Q field(const Field& f,int index)const{
        Q h{};
        for(auto p:staples[index].rest){Q a=mul(mul(f[p[0]],f[p[1]]),f[p[2]]);for(int j=0;j<4;++j)h[j]+=a[j];}
        return h;
    }
    Field initial(Random& gen,bool hot)const{
        Field f(8*sites);for(size_t i=0;i<f.size();i+=2)slice::put(f,i,hot?gen.haar():identity);return f;
    }
    void sweep(Field& f,Random& gen)const{
        for(int e=0;e<4*sites;++e){
            Q h=field(f,e);double n=std::sqrt(dot(h,h));
            if(n<1e-14)slice::put(f,2*e,gen.haar());
            else{for(auto& x:h)x/=n;slice::put(f,2*e,mul(h,gen.central(beta*n)));}
        }
    }
    double action(const Field& f)const{
        double total=0;for(auto p:faces)total+=mul(mul(f[p[0]],f[p[1]]),mul(f[p[2]],f[p[3]]))[0];
        return total;
    }
};

struct Placement{int joint;std::array<std::array<std::array<int,8>,2>,2> slots;};
using SlicePlanes=std::array<std::array<double,sites>,3>;
struct Label{int d,e,kx,ky;bool swap;};

class Observer{
    int kind;
    std::array<std::array<int,V>,L*L> tr{};
    std::vector<Placement> orbit;
    std::vector<Label> labels;
    static std::array<int,2> rotate(int k,const Label& lab){
        int x=odd::xstep(k)-odd::xstep(lab.d),y=odd::ystep(k)-odd::ystep(lab.d);
        return {lab.kx*(lab.swap?y:x),lab.ky*(lab.swap?x:y)};
    }
    static int slot(int t,int o,int q){return (t*L+o)*L*L+q;}
    SlicePlanes planes(const Field& f)const{
        SlicePlanes a{};int j=0;
        for(int mu=1;mu<4;++mu)for(int nu=mu+1;nu<4;++nu,++j)for(int t=0;t<L;++t){
            double mean=0;
            for(int r=0;r<V;++r){
                int at=t*V+r;
                auto x=mul(f[edge(at,mu)],f[edge(neighbor(at,mu),nu)]);
                auto y=mul(f[edge(at,nu)],f[edge(neighbor(at,nu),mu)]);
                mean+=(a[j][at]=dot(x,y))/V;
            }
            for(int r=0;r<V;++r)a[j][t*V+r]-=mean;
        }
        return a;
    }
public:
    explicit Observer(int c):kind(c){
        auto w=wraps.at(c);
        for(int dx=0;dx<L;++dx)for(int dy=0;dy<L;++dy)for(int r=0;r<V;++r)tr[q(dx,dy)][r]=translated(r,dx,dy);
        for(int d=0;d<8;++d)for(int e=0;e<8;++e)for(int kx:{-1,1})for(int ky:{-1,1})for(bool swap:{false,true}){
            Label lab{d,e,kx,ky,swap};auto v=rotate(e,lab);
            if(q(v[0],v[1])!=q(w[0],w[1]))continue;
            if(odd::parity(d)*odd::parity(e)!=sigma[c])throw std::logic_error("wrong seam sign");
            labels.push_back(lab);
            for(int o=0;o<L;++o)for(int dir:{-1,1}){
                Placement p{odd::parity(d)*odd::parity(e),{}};
                for(int lag=1;lag<=2;++lag)for(int arm=0;arm<2;++arm){
                    int t=o+dir*(arm?L-lag:lag),layer=mod(t),cross=(t-layer)/L;
                    for(int k=0;k<8;++k){auto a=rotate(k,lab);
                        p.slots[lag-1][arm][k]=slot(layer,o,q(dir*a[0]-cross*w[0],dir*a[1]-cross*w[1]));}
                }
                orbit.push_back(p);
            }
        }
        if(int(labels.size())!=counts[c]||int(orbit.size())!=2*L*counts[c])throw std::logic_error("label multiplicity");
    }
    Row read(const Field& f)const{
        auto a=planes(f);std::array<double,L*L*L*L> corr{};
        for(int o=0;o<L;++o)for(int lag:{1,2})for(int s=0;s<L*L;++s){
            int t=mod(o+lag);double sum=0.;
            for(const auto& p:a)for(int r=0;r<V;++r)sum+=p[t*V+r]*p[o*V+tr[s][r]];
            corr[slot(t,o,s)]=sum/(3*V);corr[slot(o,t,q(-s%L,-s/L))]=sum/(3*V);
        }
        Row out{};
        for(auto& p:orbit){
            int last=0;for(int lag:{1,2}){
                std::array<double,2> h{};
                for(int side=0;side<2;++side)for(int k=0;k<8;++k)h[side]+=odd::parity(k)*corr[p.slots[lag-1][side][k]];
                if(h[0]*h[1]<0)last=lag;
            }
            out[last]+=p.joint;out[3+last]+=1;
        }
        for(auto& x:out)x/=orbit.size();return out;
    }
    // Direct integer-cover computation for self-tests. Each time endpoint and
    // reference field is lifted separately, independently of the slot cache.
    Row direct(const Field& f)const{
        auto a=planes(f);auto w=wraps[kind];Row out{};int n=0;
        for(const auto& lab:labels)for(int o=0;o<L;++o)for(int dir:{-1,1}){
            int last=0;
            for(int lag:{1,2}){
                std::array<double,2> h{};
                for(int k=0;k<8;++k){
                    auto v=rotate(k,lab);auto& ref=tr[q(dir*v[0],dir*v[1])];
                    for(int side=0;side<2;++side){
                        int t=o+dir*(side?L-lag:lag),layer=mod(t),wrap=(t-layer)/L;
                        auto& target=tr[q(wrap*w[0],wrap*w[1])];double sum=0;
                        for(const auto& p:a)for(int r=0;r<V;++r)sum+=p[layer*V+target[r]]*p[o*V+ref[r]];
                        h[side]+=odd::parity(k)*sum;
                    }
                }
                if(h[0]*h[1]<0)last=lag;
            }
            out[last]+=odd::parity(lab.d)*odd::parity(lab.e);out[3+last]+=1;++n;
        }
        for(auto& x:out)x/=n;return out;
    }
};

void check(){
    Random rng(3152007047);double worst=0.;
    for(int c=0;c<5;++c){
        Wilson box(c);Observer obs(c);auto w=wraps[c];smeared::SpatialAPE ape(L,L);
        auto f=box.initial(rng,true);auto read=[&](const Field& u){return obs.read(ape.apply(u,1));};
        auto a=read(f),slow=obs.direct(ape.apply(f,1));double sym=0.,staple=0.;
        for(int i=0;i<6;++i)sym=std::max(sym,std::abs(a[i]-slow[i]));
        auto g=f,shift=f,refl=f;std::vector<Q> omega(sites);for(Q& z:omega)z=rng.haar();
        auto reflect=[&](int at){
            int t=at/V,r=at%V,x=-(r%L)-(t>0)*w[0],y=-(r/L%L)-(t>0)*w[1];
            return mod(-t)*V+q(x,y)+L*L*(r/(L*L));
        };
        for(int at=0;at<sites;++at)for(int mu=0;mu<4;++mu){
            int e=edge(at,mu),to=box.next[at][mu];
            slice::put(g,e,mul(mul(omega[at],f[e]),inverse(omega[to])));
            slice::put(shift,e,f[edge(box.next[at][0],mu)]);
            int reverse=mu<3;int start=reflect(reverse?to:at);
            slice::put(refl,e,f[edge(start,mu)^reverse]);
        }
        for(auto& other:{g,shift,refl}){
            auto vals=read(other);for(int i=0;i<6;++i)sym=std::max(sym,std::abs(vals[i]-a[i]));
            sym=std::max(sym,std::abs(box.action(other)-box.action(f)));
        }
        double action=box.action(f);
        for(int e=0;e<4*sites;++e){
            auto saved=f[2*e],z=rng.haar(),h=box.field(f,e);slice::put(f,2*e,z);
            staple=std::max(staple,std::abs(box.action(f)-action-dot(h,z)+dot(h,saved)));
            slice::put(f,2*e,saved);
        }
        std::cout<<c<<" labels "<<counts[c]<<" sign "<<sigma[c]<<" action, symmetry and direct "<<sym<<" staples "<<staple<<"\n";
        worst=std::max({worst,sym,staple});
    }
    if(worst>2e-9)throw std::logic_error("five seam checks");
}
}

int main(int argc,char** argv){
    using namespace five;
    if(argc==2&&std::string(argv[1])=="--check"){check();return 0;}
    if(argc!=7)return 2;
    int c=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]),
        block=std::stoi(argv[5]);auto seed=std::stoull(argv[6]);
    if(c<0||c>4||warm<0||count<=0||stride<=0||block<=0||count%(stride*block))return 2;
    Wilson box(c);Observer obs(c);smeared::SpatialAPE ape(L,L);
    Random rng(seed);auto f=box.initial(rng,seed%2);Row sum{};double action=0;
    std::cout<<std::setprecision(15)<<"# L 5 N 5 beta 2.299188 shift 1 steps 1 alpha 0.4 seam "<<c
        <<" warm "<<warm<<" count "<<count<<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2
        <<"\n# sweep plaquette w_none w1 w2 p_none p1 p2\n";
    for(int it=1;it<=warm+count;++it){
        box.sweep(f,rng);int t=it-warm;if(t<=0||t%stride)continue;
        auto row=obs.read(ape.apply(f,1));for(size_t k=0;k<row.size();++k)sum[k]+=row[k];
        action+=box.action(f)/(6*sites);
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<action/block;action=0.;for(auto& z:sum){std::cout<<' '<<z/block;z=0.;}std::cout<<'\n';
    }
}
