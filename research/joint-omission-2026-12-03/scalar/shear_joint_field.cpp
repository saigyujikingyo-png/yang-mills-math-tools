// The generated header contains the original Wilson transfer, 12 observables
// and the four-slice contraction fixed for k=2; the Python driver pins hashes.
#include "joint-frozen-k2.hpp"

namespace {
struct Edge {
    int site,mu;
    Q tangent;
    double static_score,field_norm;
};
using CutScore=std::array<double,3>; // static, backward force, forward force
using CutScores=std::vector<std::array<CutScore,3>>;
using Extra=std::array<double,8>;

class ColumnScores {
    int nt;
    std::vector<std::array<int,4>> up,down;
    std::vector<std::array<std::vector<Edge>,3>> edges;
    const double root=std::sqrt(volume);
    int wrap(int t)const {return (t+nt)%nt;}
    Q staple(const boundary::Field& x,int s,int mu,int nu,bool forward)const {
        const int u=up[s][mu];
        if(forward) return mul(mul(x[4*s+nu],x[4*up[s][nu]+mu]),inverse(x[4*u+nu]));
        const int b=down[s][nu];
        return mul(mul(inverse(x[4*b+nu]),x[4*b+mu]),x[4*up[b][mu]+nu]);
    }
    static double refresh(double strength){
        // r=1-q, twice the downward rational field-table values. A guard at
        // each threshold accommodates double arithmetic on normalized links.
        if(strength>=3.0000000001) return .4676306862;
        if(strength>=2.0000000001) return .3632769314;
        return .2402907280;
    }
public:
    explicit ColumnScores(int t):nt(t),up(t*volume),down(t*volume),edges(t){
        for(int s=0;s<t*volume;++s) for(int mu=0;mu<4;++mu){
            int step=std::array<int,4>{volume,1,side,side*side}[mu],len=mu?side:nt;
            up[s][mu]=s+step*((s/step)%len==len-1?1-len:1);
            down[s][mu]=s+step*((s/step)%len==0?len-1:-1);
        }
    }
    void prepare(const boundary::Field& x){
        for(int t=0;t<nt;++t) for(int a=0;a<3;++a){
            auto& cut=edges[t][a];cut.clear();
            int i=a+1,j=(a+1)%3+1,mu=(a+2)%3+1;
            for(int v=0;v<volume;++v){
                int coords[4]={0,v%side,(v/side)%side,v/(side*side)};
                if((coords[i]+coords[j])%2) continue;
                int s=t*volume+v;
                Q hs{},g{};
                for(int nu:{i,j}) for(bool forward:{false,true}){
                    Q h=staple(x,s,mu,nu,forward);
                    for(int k=0;k<4;++k){hs[k]+=h[k];g[k]+=(nu==i?1:-1)*h[k];}
                }
                const Q& u=x[4*s+mu];
                double p=dot(u,g); Q tangent{};
                for(int k=0;k<4;++k) tangent[k]=(beta/root)*(p*u[k]-g[k]);
                cut.push_back({s,mu,tangent,3*p/root+dot(tangent,hs),std::sqrt(dot(hs,hs))});
            }
        }
    }
    void accumulate(const boundary::Field& x,int offset,CutScores& sums,Extra* costs=nullptr)const{
        for(int t=offset;t<nt;t+=width) for(int a=0;a<3;++a){
            auto& v=sums[t][a];
            const auto& cut=edges[t][a];
            for(std::size_t e=0;e<cut.size();++e){
                const auto& link=cut[e];
                double sm=dot(link.tangent,staple(x,link.site,link.mu,0,false));
                double sp=dot(link.tangent,staple(x,link.site,link.mu,0,true));
                v[0]+=link.static_score; v[1]+=sm; v[2]+=sp;
                if(costs){
                    double sq=std::pow(link.static_score+sm+sp,2);
                    double rm=refresh(edges[wrap(t-1)][a][e].field_norm);
                    double rp=refresh(edges[wrap(t+1)][a][e].field_norm);
                    const double factor=1./(3*nt);
                    (*costs)[1]+=factor*sq*(1/rm+1/rp)/2;
                    (*costs)[2]+=factor*sq/.2402907280;
                }
            }
        }
    }
    double response(const Series& means,const CutScores& sums,int offset,int draws)const{
        double total=0;
        for(int c=offset;c<nt;c+=width) for(int a=0;a<3;++a){
            auto at=[&](int j)->const Features& {return means[wrap(c+j)][a];};
            auto J=[&](int j){return (at(j)[0]+at(j)[1])/64;};
            double right=at(2)[2]-J(1);
            double left=-at(-4)[2]-J(-1);
            const auto& s=sums[c][a];
            total+=(right*(s[0]+2*s[1])+left*(s[0]+2*s[2]))*root/2;
        }
        return total/(3*nt*draws);
    }
    Extra direct(const Series& s)const{
        Extra x{};
        for(int c=0;c<nt;++c) for(int a=0;a<3;++a){
            auto at=[&](int j)->const Features&{return s[wrap(c+j)][a];};
            auto J=[&](int j){return (at(j)[0]+at(j)[1])/64;};
            auto W=[&](int lag){return -at(-2)[2]*at(lag)[2];};
            auto B=[&](int lag){return (J(0)*at(lag)[2]-at(-2)[2]*J(lag))/2;};
            double unit=double(volume)/(3*nt);
            for(int j=0;j<3;++j) x[3+j]+=unit*(W(4+j)-2*B(3+j)+J(0)*J(j+2));
            x[6]+=unit*W(5);
        }
        return x;
    }
    // A finite change of a central dynamical link checks the magnetic signs
    // and the complete six-staple force, independently of the score formulas.
    void fixture(boundary::Field field,const SlabMeasurement& measure,const boundary::Lattice& box){
        int t=3,a=0; const Edge& e=edges[t][a][3];
        int link=4*e.site+e.mu;
        double before=measure.measure(field)[t][a][0]*root;
        const Q old=field[link];Q ufield=box.edge_staple(field,link);
        Q hminus=staple(field,e.site,e.mu,0,false),hplus=staple(field,e.site,e.mu,0,true);
        for(int k=0;k<4;++k) ufield[k]-=hminus[k]+hplus[k];
        if(std::abs(std::sqrt(dot(ufield,ufield))-e.field_norm)>2e-13) throw std::logic_error("spatial force mismatch");
        Random rng(68492501);
        Q axis=rng.haar(); double normal=dot(axis,old);
        for(int k=0;k<4;++k) axis[k]-=normal*old[k];
        const double angle=1e-5;
        Q plus{},minus{};for(int k=0;k<4;++k){plus[k]=old[k]+angle*axis[k];minus[k]=old[k]-angle*axis[k];}
        field[link]=normalized(plus);double mp=measure.measure(field)[t][a][0]*root;
        field[link]=normalized(minus);double mm=measure.measure(field)[t][a][0]*root;
        double grad=(mp-mm)/(2*angle);
        if(std::abs(grad+dot(axis,e.tangent)/beta)>1e-8||!std::isfinite(before)) throw std::logic_error("signed tangent mismatch");
    }
};

std::array<std::vector<double>,2> measure_frame(const boundary::Field& original,
        const boundary::Lattice& box,const SlabMeasurement& geometry,ColumnScores& scores,
        int nt,int draws,uint64_t stream_key,bool fixture){
    const auto initial=geometry.measure(original);
    scores.prepare(original);
    if(fixture) scores.fixture(original,geometry,box);
    Extra extra=scores.direct(initial);
    std::array<Row,2> rows{};
    for(int offset=0;offset<width;++offset){
        auto field=original;
        Series means=initial;
        CutScores sums(nt);
        scores.accumulate(original,offset,sums,&extra);
        extra[7]+=scores.response(initial,sums,offset,1);
        std::deque<Random> engines;
        for(int b=0;b<nt/width;++b) engines.emplace_back(stream_key+1000*offset+b);
        for(int draw=1;draw<draws;++draw){
            for(int b=0;b<nt/width;++b) for(int dt=0;dt<width;++dt){
                int t=(offset+b*width+dt)%nt;
                for(int v=0;v<volume;++v) for(int mu=0;mu<4;++mu)
                    if(dt||!mu) box.update_edge(field,4*(t*volume+v)+mu,beta,engines[b]);
            }
            const auto values=geometry.measure(field);
            for(int t=0;t<nt;++t) for(int a=0;a<3;++a) for(int k=0;k<3;++k) means[t][a][k]+=values[t][a][k];
            scores.accumulate(field,offset,sums);
        }
        for(auto& sl:means) for(auto& obs:sl) for(double& v:obs) v/=draws;
        const auto raw=geometry.products(initial,offset),arm=geometry.products(means,offset);
        for(std::size_t k=0;k<raw.size();++k){rows[0][k]+=raw[k]/width;rows[1][k]+=arm[k]/width;}
        extra[0]+=scores.response(means,sums,offset,draws);
    }
    if(extra[1]>extra[2]+1e-10) throw std::logic_error("inverse field cost");
    std::array<std::vector<double>,2> out;
    for(int m=0;m<2;++m){
        out[m].assign(rows[m].begin(),rows[m].end());
        out[m].push_back(m?extra[0]:extra[7]);
        out[m].insert(out[m].end(),extra.begin()+1,extra.begin()+7);
    }
    return out;
}
}

int main(int argc,char** argv){
    bool fixture=argc==2&&std::string(argv[1])=="--fixture";
    if(!fixture&&argc!=8) throw std::invalid_argument("chain frames warmup stride draws outer_seed inner_seed");
    int id=fixture?1:std::stoi(argv[1]),frames=fixture?1:std::stoi(argv[2]);
    int warm=fixture?0:std::stoi(argv[3]),stride=fixture?1:std::stoi(argv[4]);
    int draws=fixture?2:std::stoi(argv[5]),nt=fixture?32:224;
    if(id<0||frames<1||warm<0||stride<1||draws<1) throw std::invalid_argument("inputs");
    Random rng(fixture?39588597ULL:std::stoull(argv[6])+1000003ULL*id);
    uint64_t key=fixture?4237341ULL:std::stoull(argv[7]);
    boundary::Lattice box(side,nt,true);SlabMeasurement geometry(nt);ColumnScores scores(nt);
    auto field=box.initialize(rng,id%2);
    for(int j=0;j<warm;++j) box.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int frame=0;frame<frames;++frame){
        for(int j=0;j<stride;++j) box.sweep(field,beta,rng);
        auto measured=measure_frame(field,box,geometry,scores,nt,draws,key+1000000000ULL*id+100000ULL*frame,fixture);
        std::cout<<id<<','<<frame;
        for(const auto& row:measured) for(double t:row) std::cout<<','<<t;
        std::cout<<'\n';
    }
}
