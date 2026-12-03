// The included archived code supplies the original Wilson engine and spatial source.
#include "k2-geometry.hpp"

namespace {
using boundary::Field;
using Pair=std::array<double,2>;
using Triple=std::array<double,3>;
using Summary=std::array<double,22>;
constexpr double root=8., base_rate=.2402907280;

Q add(Q a,const Q& b){
    for(int i=0;i<4;i++)a[i]+=b[i];
    return a;
}
void accumulate(Q& a,const Q& b,double sign){
    for(int i=0;i<4;i++)a[i]+=sign*b[i];
}
struct LinkScore {
    Q spatial{};
    std::array<Q,2> tangent{};
    Pair middle{};
    double rate=0;
};
struct TwoArms {
    Pair past{},future{};
};
void sym(Summary& result,int position,const Pair& a,const Pair& b,double weight){
    result[position]+=weight*a[0]*b[0];
    result[position+1]+=.5*weight*(a[0]*b[1]+a[1]*b[0]);
    result[position+2]+=weight*a[1]*b[1];
}
class Sampler{
    int nt;
    int wrap(int t)const{return (t+nt)%nt;}
    std::vector<std::array<int,4>> up,down;
    std::vector<std::array<LinkScore,3>> score;
    std::vector<std::array<int,3>> parity;
    std::vector<std::array<Pair,6>> totals;
    SlabMeasurement geometry;
    Q pin(const Field& f,int s,int mu,int nu,bool positive,bool tall=false)const{
        int start=positive?s:down[s][nu];
        int neighbour=positive?up[s][nu]:start;
        int last=up[start][mu];
        Q inner=f[4*neighbour+mu];
        if(tall){
            inner=mul(inner,f[4*up[neighbour][mu]+mu]);
            last=up[last][mu];
        }
        const Q& a=f[4*start+nu];const Q& b=f[4*last+nu];
        return positive?mul(mul(a,inner),inverse(b)):mul(mul(inverse(a),inner),b);
    }
    void prepare(const Field& f){
        std::vector<Q> longpin(nt*volume);
        for(int a=0;a<3;a++){
            int i=a+1,j=(a+1)%3+1,mu=(a+2)%3+1;
            for(int s=0;s<nt*volume;s++){
                LinkScore& edge=score[s][a];
                Q g{},h{},r{};
                for(int nu:{i,j})for(bool forward:{false,true}){
                    double sign=nu==i?1.:-1.;
                    Q v=pin(f,s,mu,nu,forward);
                    accumulate(g,v,sign);accumulate(h,v,1.);
                    accumulate(r,pin(f,s,mu,nu,forward,true),sign);
                }
                longpin[s]=r;
                edge.spatial=h;edge.tangent[0]=g;
                edge.rate=base_rate+.019*std::max(0.,dot(h,h)-1./64-1e-9);
            }
            for(int s=0;s<nt*volume;s++){
                LinkScore& edge=score[s][a];
                int next=up[s][mu],prev=down[s][mu];
                edge.tangent[1]=add(mul(longpin[s],inverse(f[4*next+mu])),
                                    mul(inverse(f[4*prev+mu]),longpin[prev]));
                auto& u=f[4*s+mu];
                for(int k=0;k<2;k++){
                    Q& g=edge.tangent[k];
                    double p=dot(u,g);
                    for(int l=0;l<4;l++)g[l]=(beta/root)*(p*u[l]-g[l]);
                    edge.middle[k]=3*p/root+dot(g,edge.spatial);
                }
            }
        }
    }
    void cut(const Field& f,int t,std::array<TwoArms,3>& sums,Summary* out){
        double unit=1./(6*nt);
        for(int a=0;a<3;a++){
            int mu=(a+2)%3+1;
            std::array<Pair,2> bias{};
            for(int v=0;v<volume;v++){
                int s=t*volume+v,g=parity[v][a];
                const LinkScore& link=score[s][a];
                Q hm=pin(f,s,mu,0,false),hp=pin(f,s,mu,0,true);
                Pair local{};
                for(int k=0;k<2;k++){
                    double m=dot(link.tangent[k],hm),p=dot(link.tangent[k],hp);
                    sums[a].past[k]+=(link.middle[k]+2*m)/2;
                    sums[a].future[k]+=(link.middle[k]+2*p)/2;
                    local[k]=link.middle[k]+m+p;
                }
                if(!out)continue;
                double rm=score[down[s][0]][a].rate,rp=score[up[s][0]][a].rate;
                double inv=2/(rm+rp),diff=(rp-rm)/(rp+rm);
                for(int k=0;k<2;k++){
                    totals[t][2*a+g][k]+=local[k];
                    bias[g][k]+=diff*local[k];
                }
                sym(*out,10,local,local,unit*(inv-1-diff*diff));
                sym(*out,13,local,local,unit*(.5/rp+.5/rm-1));
                sym(*out,16,local,local,unit*(1/base_rate-1));
                sym(*out,19,local,local,unit);
            }
            if(out)for(const Pair& v:bias)sym(*out,10,v,v,unit);
        }
    }
    void response(Summary& out,int index,const Series& w,const std::vector<std::array<TwoArms,3>>& arms,
                  int offset,int step,int n)const{
        for(int t=offset;t<nt;t+=step)for(int a=0;a<3;a++){
            auto at=[&](int k)->const Features&{return w[wrap(t+k)][a];};
            double yp=at(2)[2]-(at(1)[0]+at(1)[1])/64;
            double ym=-at(-4)[2]-(at(-1)[0]+at(-1)[1])/64;
            for(int k=0;k<2;k++)out[index+k]+=root*(yp*arms[t][a].past[k]+ym*arms[t][a].future[k])
                *step/(6.*nt*n*n);
        }
    }
public:
    explicit Sampler(int period):nt(period),up(nt*volume),down(nt*volume),
        score(nt*volume),parity(volume),totals(nt),geometry(nt){
        for(int s=0;s<nt*volume;s++)for(int mu=0;mu<4;mu++){
            int stride=std::array<int,4>{volume,1,side,side*side}[mu],length=mu?side:nt;
            int c=(s/stride)%length;
            up[s][mu]=s+stride*(c==length-1?1-length:1);
            down[s][mu]=s+stride*(c==0?length-1:-1);
        }
        for(int v=0;v<volume;v++){
            std::array<int,3> c{v%side,v/side%side,v/(side*side)};
            for(int a=0;a<3;a++)parity[v][a]=(c[a]+c[(a+1)%3])%2;
        }
    }
    Summary frame(const Field& original,const boundary::Lattice& box,int frame_id,int draws,
                  std::uint64_t inner_key){
        prepare(original);
        Summary out{};
        auto w=geometry.measure(original);
        std::vector<std::array<TwoArms,3>> raw(nt);
        std::fill(totals.begin(),totals.end(),std::array<Pair,6>{});
        for(int t=0;t<nt;t++)cut(original,t,raw[t],&out);
        response(out,0,w,raw,0,1,1);
        for(int t=0;t<nt;t++)for(int j=0;j<6;j++){
            sym(out,4,totals[t][j],totals[t][j],1./(6*nt));
            sym(out,7,totals[t][j],totals[wrap(t+1)][j],1./(6*nt));
        }
        for(int offset=frame_id%2;offset<4;offset+=2){
            Field f=original;
            auto average=w;auto arms=raw;
            std::deque<Random> streams;
            for(int block=0;block<nt/width;block++)streams.emplace_back(inner_key+1000*offset+block);
            for(int draw=1;draw<draws;draw++){
                for(int block=0;block<nt/width;block++)for(int dt=0;dt<width;dt++){
                    int t=wrap(offset+width*block+dt);
                    for(int j=0;j<volume;j++)for(int mu=0;mu<4;mu++)
                        if(dt>0||mu==0)box.update_edge(f,4*(t*volume+j)+mu,beta,streams[block]);
                }
                const auto values=geometry.measure(f);
                for(int t=0;t<nt;t++)for(int a=0;a<3;a++)for(int k=0;k<3;k++)
                    average[t][a][k]+=values[t][a][k];
                for(int t=offset;t<nt;t+=width)cut(f,t,arms[t],nullptr);
            }
            Summary layered{};
            response(layered,2,average,arms,offset,width,draws);
            for(int k=2;k<4;k++)out[k]+=.5*layered[k];
        }
        return out;
    }
};
}
int main(int argc,char** argv){
    if(argc!=8)throw std::invalid_argument("index frames warmup stride draws outer inner");
    int id=std::stoi(argv[1]),n=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),draws=std::stoi(argv[5]);
    bool fixture=id==-1;
    int period=fixture?32:224;
    Random rng(std::stoull(argv[6])+1000003ULL*(fixture?0:id));
    boundary::Lattice box(side,period,true);
    Sampler sampler(period);
    auto field=box.initialize(rng,id%2!=0);
    for(int i=0;i<warm;i++)box.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int k=0;k<n;k++){
        for(int i=0;i<stride;i++)box.sweep(field,beta,rng);
        auto row=sampler.frame(field,box,k,draws,std::stoull(argv[7])+1000000000ULL*(fixture?0:id)+100000ULL*k);
        if(fixture)for(const auto& q:field)std::cout<<q[0]<<','<<q[1]<<','<<q[2]<<','<<q[3]<<'\n';
        std::cout<<id<<','<<k;
        for(double x:row)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
