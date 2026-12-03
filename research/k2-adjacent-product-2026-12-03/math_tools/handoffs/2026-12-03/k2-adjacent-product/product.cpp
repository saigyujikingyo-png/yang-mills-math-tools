// The included archived code supplies the original Wilson engine and spatial source.
#include "k2-geometry.hpp"

namespace {
using boundary::Field;
using Pair=std::array<double,3>;   // M, R and the adjoining plaquette product
using Triple=std::array<double,3>;
using Summary=std::array<double,78>;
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
    std::array<Q,3> tangent{};
    Q full{},avg{},axis{},coef{},tall{};
    double transverse=0,extra=0;
    Pair middle{};
    double rate=0;
};
struct TwoArms {
    Pair past{},future{};
};
void sym(Summary& result,int position,const Pair& a,const Pair& b,double weight){
    for(int i=0;i<3;i++)for(int j=i;j<3;j++) {
        result[position++]+=(i==j?weight*a[i]*b[j]:.5*weight*(a[i]*b[j]+a[j]*b[i]));
    }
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
                edge.tall=longpin[s];
                Q product{};
                for(int nu:{i,j})for(bool fw:{false,true}){
                    Q g=pin(f,s,mu,nu,fw);
                    double value=dot(f[4*next+mu],pin(f,next,mu,nu,fw))
                                +dot(f[4*prev+mu],pin(f,prev,mu,nu,fw));
                    accumulate(product,g,(nu==i?1.:-1.)*value);
                }
                edge.tangent[2]=product;
                auto& u=f[4*s+mu];
                edge.full=add(add(edge.spatial,pin(f,s,mu,0,false)),pin(f,s,mu,0,true));
                const double n=std::sqrt(dot(edge.full,edge.full)),r2=beta*beta*n*n;
                double z=0;
                for(int h=40;h>=2;--h)z=1/(2*h+r2*z);
                edge.transverse=z;
                edge.extra=1-4*z-r2*z*z;
                for(int h=0;h<4;h++) {
                    edge.avg[h]=beta*z*edge.full[h];
                    edge.axis[h]=n>0?edge.full[h]/n:0;
                    edge.coef[h]=((3+beta*dot(u,edge.full))*u[h]-beta*edge.full[h])/root;
                }
                for(int k=0;k<3;k++){
                    Q& g=edge.tangent[k];
                    double p=dot(u,g);
                    for(int l=0;l<4;l++)g[l]=(beta/root)*(p*u[l]-g[l]);
                    edge.middle[k]=3*p/root+dot(g,edge.spatial);
                }
            }
        }
    }
    void extras(const Field& f,int t,int a,Summary& out){
        int i=a+1,j=(a+1)%3+1,mu=(a+2)%3+1;
        const double unit=1./(6*nt);
        std::array<Pair,volume> one{};
        for(int v=0;v<volume;v++){
            int s=t*volume+v;
            auto& e=score[s][a];
            Q hm=pin(f,s,mu,0,false),hp=pin(f,s,mu,0,true);
            for(int k=0;k<3;k++)one[v][k]=e.middle[k]+dot(e.tangent[k],hm)+dot(e.tangent[k],hp);
        }
        for(int v=0;v<volume;v++){
            int s=t*volume+v,n=up[s][mu],w=n%volume;
            const auto& e=score[s][a];const auto& b=score[n][a];
            auto rate=[&](int site,int side){
                return score[side>0?up[site][0]:down[site][0]][a].rate;
            };
            const double rp=rate(s,1),rm=rate(s,-1),rho=.5*(rp+rm);
            const double h=1-.5*((1-rp)*(1-rate(n,1))+(1-rm)*(1-rate(n,-1)));
            Q u=f[4*s+mu],q=f[4*n+mu];
            accumulate(u,e.avg,-1.);accumulate(q,b.avg,-1.);
            Pair lo{},hi{},both{};
            lo[1]=dot(e.coef,mul(e.tall,inverse(q)));
            hi[1]=dot(b.coef,mul(inverse(u),e.tall));
            for(int nu:{i,j})for(bool fw:{false,true}){
                Q l=pin(f,s,mu,nu,fw),r=pin(f,n,mu,nu,fw);
                double sign=nu==i?1.:-1.;
                lo[2]+=sign*dot(e.coef,l)*dot(q,r);
                hi[2]+=sign*dot(b.coef,r)*dot(u,l);
            }
            for(int k=0;k<3;k++) {
                one[v][k]-=lo[k];one[w][k]-=hi[k];
                both[k]=lo[k]+hi[k];
            }
            sym(out,48,both,both,unit);
            sym(out,54,both,both,unit*(1/h-1));
            // Condition on all columns except the selected links at t +/- 1.
            for(bool fw:{false,true}){
                int site=fw?up[s][0]:down[s][0];
                const auto& y=score[site][a];
                int z=fw?s:site;
                auto rot=[&](Q u){
                    Q x=f[4*z],v=f[4*up[z][mu]];
                    return fw?mul(mul(x,u),inverse(v)):mul(mul(inverse(x),u),v);
                };
                auto axis=rot(y.axis);
                int c=0;
                for(int k=0;k<3;k++)for(int l=k;l<3;l++,c++){
                    const auto& x=e.tangent[k];const auto& z0=e.tangent[l];
                    double val=y.transverse*dot(x,z0)+y.extra*dot(x,axis)*dot(z0,axis);
                    out[60+c]+=unit*val;
                    out[66+c]+=unit*val/rho;
                    if(fw)out[72+c]-=.5*unit*(dot(x,rot(y.tangent[l]))+
                                          dot(z0,rot(y.tangent[k])))/beta;
                }
            }
        }
        for(int v=0;v<volume;v++){
            int s=t*volume+v;
            double rho=.5*(score[down[s][0]][a].rate+score[up[s][0]][a].rate);
            sym(out,42,one[v],one[v],unit);
            sym(out,54,one[v],one[v],unit*(1/rho-1));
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
                for(int k=0;k<3;k++){
                    double m=dot(link.tangent[k],hm),p=dot(link.tangent[k],hp);
                    sums[a].past[k]+=(link.middle[k]+2*m)/2;
                    sums[a].future[k]+=(link.middle[k]+2*p)/2;
                    local[k]=link.middle[k]+m+p;
                }
                if(!out)continue;
                double rm=score[down[s][0]][a].rate,rp=score[up[s][0]][a].rate;
                double inv=2/(rm+rp),diff=(rp-rm)/(rp+rm);
                for(int k=0;k<3;k++){
                    totals[t][2*a+g][k]+=local[k];
                    bias[g][k]+=diff*local[k];
                }
                sym(*out,18,local,local,unit*(inv-1-diff*diff));
                sym(*out,24,local,local,unit*(.5/rp+.5/rm-1));
                sym(*out,30,local,local,unit*(1/base_rate-1));
                sym(*out,36,local,local,unit);
            }
            if(out)extras(f,t,a,*out);
            if(out)for(const Pair& v:bias)sym(*out,18,v,v,unit);
        }
    }
    void response(Summary& out,int index,const Series& w,const std::vector<std::array<TwoArms,3>>& arms,
                  int offset,int step,int n)const{
        for(int t=offset;t<nt;t+=step)for(int a=0;a<3;a++){
            auto at=[&](int k)->const Features&{return w[wrap(t+k)][a];};
            double yp=at(2)[2]-(at(1)[0]+at(1)[1])/64;
            double ym=-at(-4)[2]-(at(-1)[0]+at(-1)[1])/64;
            for(int k=0;k<3;k++)out[index+k]+=root*(yp*arms[t][a].past[k]+ym*arms[t][a].future[k])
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
            sym(out,6,totals[t][j],totals[t][j],1./(6*nt));
            sym(out,12,totals[t][j],totals[wrap(t+1)][j],1./(6*nt));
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
            response(layered,3,average,arms,offset,width,draws);
            for(int k=3;k<6;k++)out[k]+=.5*layered[k];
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
