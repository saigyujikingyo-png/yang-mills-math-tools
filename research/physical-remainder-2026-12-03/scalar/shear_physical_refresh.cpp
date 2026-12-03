// One x-colour and its translates. A source is paired only with the opposite temporal pin.
#include "physical-source.hpp"
namespace {
using boundary::Field;
constexpr double p0=.2402907280;
using Row17=std::array<double,17>;
using Pair=std::array<double,2>;
using Scores=std::vector<std::array<Pair,6>>;
struct Pin {
    Q tangent;
    double spatial,rate;
};
struct Physical {
    int nt;
    std::vector<std::array<int,4>> up,down;
    std::vector<std::array<Pin,3>> pin;
    SlabMeasurement read;
    double root=std::sqrt(volume);
    explicit Physical(int period):nt(period),up(nt*volume),down(nt*volume),pin(nt*volume),read(nt) {
        for(int s=0;s<nt*volume;s++) for(int d=0;d<4;d++){
            int stride=std::array<int,4>{volume,1,side,side*side}[d],n=d?side:nt,j=(s/stride)%n;
            up[s][d]=s+stride*(j==n-1?1-n:1);
            down[s][d]=s+stride*(j==0?n-1:-1);
        }
    }
    int wrap(int t)const{return (t+nt)%nt;}
    Q staple(const Field& f,int s,int i,int j,bool plus)const{
        if(plus)return mul(mul(f[4*s+j],f[4*up[s][j]+i]),inverse(f[4*up[s][i]+j]));
        int r=down[s][j];
        return mul(mul(inverse(f[4*r+j]),f[4*r+i]),f[4*up[r][i]+j]);
    }
    void prepare(const Field& f,bool fixture){
        for(int s=0;s<nt*volume;s++) for(int a=0;a<3;a++){
            int i=a+1,k=(a+2)%3+1;
            Q g{},h{};
            for(int j=1;j<=3;j++)if(j!=i)for(bool positive:{false,true}){
                Q b=staple(f,s,i,j,positive);
                for(int r=0;r<4;r++){h[r]+=b[r];if(j==k)g[r]+=b[r];}
            }
            const Q& u=f[4*s+i];double p=dot(g,u);
            auto& e=pin[s][a];
            for(int r=0;r<4;r++)e.tangent[r]=beta*(p*u[r]-g[r])/root;
            e.spatial=3*p/root+dot(e.tangent,h);
            e.rate=p0+.019*std::max(0.,dot(h,h)-1./64-1.e-9);
            if(fixture){
                std::array<double,6> v={e.tangent[0],e.tangent[1],e.tangent[2],e.tangent[3],e.spatial,e.rate};
                std::cout.write(reinterpret_cast<char*>(v.data()),sizeof(v));
            }
        }
    }
    void force(const Field& f,int start,int step,Scores& sums,Row17* costs)const{
        for(int t=start;t<nt;t+=step)for(int site=0;site<volume;site++){
            int s=t*volume+site;
            int xyz[3]={site%side,(site/side)%side,site/(side*side)};
            for(int a=0;a<3;a++){
                int i=a+1;auto& e=pin[s][a];
                int parity=(xyz[(a+1)%3]+xyz[(a+2)%3])%2;
                double m=dot(e.tangent,staple(f,s,i,0,false));
                double p=dot(e.tangent,staple(f,s,i,0,true));
                auto& q=sums[t][2*a+parity];
                q[0]+=e.spatial+2*m;q[1]+=e.spatial+2*p;
                if(costs){
                    double inv=(1/pin[up[s][0]][a].rate+1/pin[down[s][0]][a].rate)/2;
                    double z=e.spatial+m+p;
                    (*costs)[15]+=z*z*inv/(6*nt);
                    (*costs)[16]+=z*z*(1/p0-inv)/(6*nt);
                }
            }
        }
    }
    void products(const Series& m,const Scores& scores,int offset,int step,int draws,Row17& out)const{
        double c=double(step)/(nt*3);
        for(int t=offset;t<nt;t+=step)for(int a=0;a<3;a++){
            auto f=[&](int lag){return root*m[wrap(t+lag)][a][2]/draws;};
            for(int j=0;j<12;j++)out[j]-=c*f(-j-2)*f(j);
            for(int j=0;j<3;j++)for(int parity=0;parity<2;parity++){
                int r=1+4*j;auto s=scores[t][2*a+parity];
                out[j+12]+=c*(f(r)*s[0]-f(-r-2)*s[1])/(4*draws);
            }
        }
    }
    std::array<Row17,2> measure(const Field& initial,const boundary::Lattice& box,int offset,
                                int draws,uint64_t key,bool fixture){
        prepare(initial,fixture);
        std::array<Row17,2> out{};
        Scores sums(nt);
        force(initial,0,1,sums,&out[0]);
        auto m=read.measure(initial);
        products(m,sums,0,1,1,out[0]);
        Field f=initial;
        std::deque<Random> streams;
        for(int b=0;b<nt/width;++b)streams.emplace_back(key+b);
        for(int r=1;r<draws;++r){
            for(int b=0;b<nt/width;++b)for(int i=0;i<width;++i){
                int t=wrap(offset+b*width+i);
                for(int s=0;s<volume;++s)for(int j=0;j<4;++j)
                    if(i||!j)box.update_edge(f,4*(t*volume+s)+j,beta,streams[b]);
            }
            auto v=read.measure(f);
            for(int t=0;t<nt;++t)for(int a=0;a<3;++a)m[t][a][2]+=v[t][a][2];
            force(f,offset,width,sums,nullptr);
        }
        for(int t=offset;t<nt;t+=width)for(int s=0;s<volume;++s)for(int j=1;j<4;++j){
            int e=4*(t*volume+s)+j;
            if(f[e]!=initial[e])throw std::logic_error("cut moved");
        }
        products(m,sums,offset,width,draws,out[1]);
        for(int k=15;k<17;++k)out[1][k]=out[0][k];
        return out;
    }
};
}
int main(int argc,char** argv){
    if(argc!=8)throw std::invalid_argument("chain frames warmup stride draws outer inner");
    int id=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),draws=std::stoi(argv[5]);
    bool fixture=id<0;
    if(fixture)id=-id-1;
    int nt=fixture?32:288;
    boundary::Lattice box(side,nt,true);
    Random rng(std::stoull(argv[6])+1000000007ULL*side+1000003ULL*id);
    auto f=box.initialize(rng,id%2!=0);
    Physical observer(nt);
    for(int r=0;r<warm;++r)box.sweep(f,beta,rng);
    std::cout<<std::setprecision(17);
    for(int j=0;j<frames;++j){
        for(int r=0;r<stride;++r)box.sweep(f,beta,rng);
        if(fixture)std::cout.write(reinterpret_cast<char*>(f.data()),f.size()*sizeof(Q));
        auto values=observer.measure(f,box,(id+j)%width,draws,
            std::stoull(argv[7])+1000000000000ULL*side+1000000ULL*id+1000ULL*j,fixture);
        std::cout<<id<<','<<j;
        for(const auto& row:values)for(double v:row)std::cout<<','<<v;
        std::cout<<'\n';
    }
}
