// Complete two-slice bridge for r1=P^8 v-P^4 J, on the same h=4a lattice.
#include "physical-transfer.hpp"
namespace {
constexpr int length=12, basis=3;
using Poly=std::array<double,basis>;
using Split=std::array<Poly,3>; // central density and the two temporal forces
using Times=std::vector<std::array<Split,3>>;
using VRow=std::array<double,16>;
struct Tangents {int s,mu;Poly center;std::array<Q,basis> gradient;};

class BridgeScores {
    int nt;
    std::vector<std::array<int,4>> plus,minus;
    std::vector<std::array<std::vector<Tangents>,3>> slices;
    int wrap(int t)const{return (t+nt)%nt;}
    const double root=std::sqrt(volume);
    Q staple(const boundary::Field& f,int s,int mu,int nu,bool forward)const{
        if(forward)return mul(mul(f[4*s+nu],f[4*plus[s][nu]+mu]),inverse(f[4*plus[s][mu]+nu]));
        int b=minus[s][nu];
        return mul(mul(inverse(f[4*b+nu]),f[4*b+mu]),f[4*plus[b][mu]+nu]);
    }
public:
    explicit BridgeScores(int n):nt(n),plus(n*volume),minus(n*volume),slices(n){
        for(int s=0;s<n*volume;++s) for(int j=0;j<4;++j){
            int d=std::array<int,4>{volume,1,side,side*side}[j],l=j?side:nt,coord=s/d%l;
            plus[s][j]=s+d*(coord==l-1?1-l:1);minus[s][j]=s+d*(coord? -1:l-1);
        }
    }
    void prepare(const boundary::Field& f){
        for(int t=0;t<nt;++t) for(int a=0;a<3;++a){
            int i=a+1,j=(a+1)%3+1,mu=(a+2)%3+1;
            auto& links=slices[t][a];links.clear();
            for(int site=0;site<volume;++site){
                int s=t*volume+site;
                Q g{},hs{},b{};
                for(int nu:{i,j})for(bool fw:{false,true}){
                    auto h=staple(f,s,mu,nu,fw);
                    for(int k=0;k<4;++k){hs[k]+=h[k];g[k]+=(nu==i?1:-1)*h[k];}
                }
                for(int k=0;k<4;++k)b[k]=hs[k]/4;
                const auto& u=f[4*s+mu];
                double p=dot(u,g),z=dot(u,b),gb=dot(g,b),bb=dot(b,b);
                const Poly A{1,z,2*z*z-1},D{0,1,4*z},D2{0,0,4};
                Tangents e{s,mu,{},{}};
                for(int k=0;k<basis;++k){
                    for(int m=0;m<4;++m)
                        e.gradient[k][m]=-(beta/root)*(A[k]*(g[m]-p*u[m])+p*D[k]*(b[m]-z*u[m]));
                    const double lap=3*p*A[k]+(5*p*z-2*gb)*D[k]-p*(bb-z*z)*D2[k];
                    e.center[k]=lap/root+dot(e.gradient[k],hs);
                }
                links.push_back(e);
            }
        }
    }
    void add(const boundary::Field& f,int offset,int stride,Times& sums)const{
        for(int t=offset;t<nt;t+=stride)for(int a=0;a<3;++a){
            auto& o=sums[t][a];
            for(auto const& e:slices[t][a]){
                const auto hm=staple(f,e.s,e.mu,0,false),hp=staple(f,e.s,e.mu,0,true);
                for(int k=0;k<basis;++k){
                    o[0][k]+=e.center[k];o[1][k]+=dot(e.gradient[k],hm);o[2][k]+=dot(e.gradient[k],hp);
                }
            }
        }
    }
    void response(const Series& series,const Times& score,int off,int stride,int draws,double weight,VRow& row)const{
        for(int c=off;c<nt;c+=stride)for(int a=0;a<3;++a){
            auto word=[&](int n){const auto& j=series[wrap(c+n)][a];return (j[0]+j[1])/64;};
            double r=root*(series[wrap(c+8)][a][2]-word(4));
            double l=root*(-series[wrap(c-10)][a][2]-word(-4));
            const auto& s=score[c][a];
            const double factor=weight*stride/(3*nt);
            for(int k=0;k<basis;++k)row[k]+=factor*(r*(s[0][k]+2*s[1][k])+l*(s[0][k]+2*s[2][k]))/(2*draws);
            row[15]+=factor*r*l;
        }
    }
    void costs(const Times& score,VRow& row)const{
        for(int t=0;t<nt;++t)for(int a=0;a<3;++a){
            auto value=[&](int dt,int k){
                const auto& s=score[wrap(t+dt)][a];return s[0][k]+s[1][k]+s[2][k];};
            for(int dt=0;dt<=1;++dt){
                int n=3+6*dt;
                for(int i=0;i<basis;++i)for(int j=i;j<basis;++j)
                    row[n++]+=(value(0,i)*value(dt,j)+value(0,j)*value(dt,i))/(6*nt);
            }
        }
    }
};
std::array<VRow,2> read_frame(const boundary::Field& field,const boundary::Lattice& box,
        const SlabMeasurement& geometry,BridgeScores& bridge,int nt,int first,int draws,uint64_t key){
    bridge.prepare(field);
    const auto original=geometry.measure(field);
    Times full(nt);bridge.add(field,0,1,full);
    std::array<VRow,2> rows{};
    bridge.costs(full,rows[0]);rows[1]=rows[0];bridge.response(original,full,0,1,1,1,rows[0]);
    for(int cut=0;cut<2;++cut){
        int off=(first+cut*6)%length;
        auto f=field;
        Times scores(nt);
        for(int t=off;t<nt;t+=length)scores[t]=full[t];
        Series means=original;
        std::deque<Random> engines;
        for(int b=0;b<nt/length;++b)engines.emplace_back(key+1000*off+b);
        for(int draw=1;draw<draws;++draw){
            for(int b=0;b<nt/length;++b)for(int dt=0;dt<length;++dt){
                int t=(off+b*length+dt)%nt;
                for(int s=0;s<volume;++s)for(int j=0;j<4;++j)
                    if(dt||j==0)box.update_edge(f,4*(t*volume+s)+j,beta,engines[b]);
            }
            auto vals=geometry.measure(f);
            for(int t=0;t<nt;++t)for(int a=0;a<3;++a)for(int j=0;j<3;++j)means[t][a][j]+=vals[t][a][j];
            bridge.add(f,off,length,scores);
        }
        for(auto& layer:means)for(auto& d:layer)for(double& x:d)x/=draws;
        bridge.response(means,scores,off,length,draws,.5,rows[1]);
    }
    return rows;
}
}
int main(int argc,char** argv){
    bool fixture=argc>=2&&std::string(argv[1])=="--fixture";
    if(!fixture&&argc!=8)throw std::invalid_argument("chain,frames,warmup,stride,draws,outer,inner");
    int tag=fixture?1:std::stoi(argv[1]),frames=fixture?1:std::stoi(argv[2]);
    int warm=fixture?0:std::stoi(argv[3]),stride=fixture?1:std::stoi(argv[4]);
    int draws=fixture?2:std::stoi(argv[5]),nt=fixture?24:288;
    if(tag<0||frames<1||warm<0||stride<1||draws<1)throw std::invalid_argument("bad schedule");
    uint64_t outer=fixture?38751437ULL:std::stoull(argv[6]);
    uint64_t inner=fixture?92457179ULL:std::stoull(argv[7]);
    Random rng(outer+1000000007ULL*side+1000003ULL*tag);
    boundary::Lattice box(side,nt,true);
    auto field=box.initialize(rng,tag%2);
    SlabMeasurement geometry(nt);BridgeScores bridge(nt);
    for(int w=0;w<warm;++w)box.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int frame=0;frame<frames;++frame){
        for(int j=0;j<stride;++j)box.sweep(field,beta,rng);
        if(fixture&&argc==3&&std::string(argv[2])=="field"){
            std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(Q));return 0;
        }
        auto r=read_frame(field,box,geometry,bridge,nt,(frame+5*tag)%length,draws,
                          inner+1000000000000ULL*side+1000000000ULL*tag+100000ULL*frame);
        std::cout<<tag<<','<<frame;
        for(auto const& method:r)for(double x:method)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
