// Fixed physical distance to the center on several true 6^3 Wilson time tori.
#define YM_ODD_WILSON_LIBRARY
#define YM_MIXED_SLICE_EXTENDED_CHECK
#include "mixed_odd_wilson.cpp"

namespace deeper {
constexpr int L=6,V=L*L*L,S=2;
using Field=slice::Fields;
using Eight=std::array<double,8>;
using Planes=std::array<std::vector<double>,3>;
constexpr int counts[3]={96,64,40};
constexpr int signed_counts[3]={96,-48,24};
constexpr double beta=2.510363;

struct Slot {
    int sign;
    std::array<std::array<std::array<int,8>,2>,2> table{};
};
struct Rotation {
    int left,right;
    std::array<int,8> x{},y{};
};

class Reader {
    int n,seam;
    std::vector<Rotation> rotations;
    std::vector<Slot> placements;
    std::array<std::array<int,V>,9> moves{};
    static int shift(int x,int y){return slice::mod(x,3)+3*slice::mod(y,3);}
    int index(int target,int ref,int s)const{return 9*(n*target+ref)+s;}
    Planes planes(const slice::Box& box,const Field& f)const{
        Planes p{};int j=0;
        for(int a=1;a<=3;++a)for(int b=a+1;b<=3;++b,++j){
            p[j].resize(n*V);
            for(int t=0;t<n;++t){
                double mean=0.;
                for(int r=0;r<V;++r)mean+=(p[j][t*V+r]=box.halftrace(f,t*V+r,a,b,S))/V;
                for(int r=0;r<V;++r)p[j][t*V+r]-=mean;
            }
        }
        return p;
    }
public:
    Reader(int period,int c):n(period),seam(c){
        if((n!=6&&n!=8&&n!=10)||c<0||c>2)throw std::invalid_argument("geometry");
        for(int x=0;x<3;++x)for(int y=0;y<3;++y)for(int r=0;r<V;++r)
            moves[shift(x,y)][r]=slice::mod(r%L+S*x,L)+L*slice::mod(r/L%L+S*y,L)+L*L*(r/(L*L));
        for(int d=0;d<8;++d)for(int e=0;e<8;++e)for(int kx:{-1,1})for(int ky:{-1,1})for(bool swap:{false,true}){
            auto transform=[&](int tag){
                int x=odd::xstep(tag)-odd::xstep(d),y=odd::ystep(tag)-odd::ystep(d);
                return std::array<int,2>{kx*(swap?y:x),ky*(swap?x:y)};
            };
            auto w=transform(e);
            if(shift(w[0],w[1])!=shift(c>=1,c==2))continue;
            Rotation p{odd::parity(d),odd::parity(e),{},{}};
            for(int k=0;k<8;++k){auto u=transform(k);p.x[k]=u[0];p.y[k]=u[1];}
            rotations.push_back(p);
        }
        int signs=0;
        for(const auto& rot:rotations){
            signs+=rot.left*rot.right;
            for(int o=0;o<n;++o)for(int dir:{-1,1}){
                Slot p{rot.left*rot.right,{}};
                for(int pair=0;pair<2;++pair)for(int arm=0;arm<2;++arm){
                    int b=n/2-2+pair,lift=o+dir*(arm?n-b:b),t=slice::mod(lift,n),turn=(lift-t)/n;
                    for(int k=0;k<8;++k)
                        p.table[pair][arm][k]=index(t,o,shift(dir*rot.x[k]-turn*(c>=1),dir*rot.y[k]-turn*(c==2)));
                }
                placements.push_back(p);
            }
        }
        if(int(rotations.size())!=counts[c]||signs!=signed_counts[c])throw std::logic_error("label orbit");
    }
    Eight measure(const slice::Box& box,const Field& f)const{
        auto p=planes(box,f);
        std::vector<double> cross(n*n*9);
        for(int o=0;o<n;++o)for(int b=n/2-2;b<n/2;++b){
            int t=(o+b)%n;
            for(int s=0;s<9;++s){
                double sum=0.;for(const auto& a:p)for(int r=0;r<V;++r)sum+=a[t*V+r]*a[o*V+moves[s][r]];
                cross[index(t,o,s)]=sum/(3*V);
                cross[index(o,t,shift(-(s%3),-(s/3)))]=sum/(3*V);
            }
        }
        Eight out{};
        for(const auto& origin:placements){
            int code=0;
            for(int j=0;j<2;++j){
                double h[2]={};
                for(int arm=0;arm<2;++arm)for(int k=0;k<8;++k)
                    h[arm]+=odd::parity(k)*cross[origin.table[j][arm][k]];
                if(h[0]*h[1]<0)code|=1<<j;
            }
            out[code]+=origin.sign;out[4+code]+=1.;
        }
        for(double& v:out)v/=placements.size();return out;
    }
    Eight direct(const slice::Box& box,const Field& f)const{
        auto a=planes(box,f);Eight out{};
        for(const auto& p:rotations)for(int o=0;o<n;++o)for(int dir:{-1,1}){
            int code=0;
            for(int j=0;j<2;++j){
                double h[2]={};int b=n/2-2+j;
                for(int arm=0;arm<2;++arm){
                    int lifted=o+dir*(arm?n-b:b),t=slice::mod(lifted,n),turn=(lifted-t)/n;
                    const auto& at=moves[shift(turn*(seam>=1),turn*(seam==2))];
                    for(int k=0;k<8;++k){
                        const auto& ref=moves[shift(dir*p.x[k],dir*p.y[k])];double sum=0.;
                        for(const auto& g:a)for(int r=0;r<V;++r)sum+=g[t*V+at[r]]*g[o*V+ref[r]];
                        h[arm]+=odd::parity(k)*sum;
                    }
                }
                if(h[0]*h[1]<0)code|=1<<j;
            }
            out[code]+=p.left*p.right;out[4+code]+=1.;
        }
        for(double& v:out)v/=placements.size();return out;
    }
};

void check(){
    Random rng(892310953);double worst=0.;
    for(int n:{6,8,10})for(int c=0;c<3;++c){
        slice::Box box(L,n,S,c);box.check(rng);Reader reader(n,c);smeared::SpatialAPE ape(L,n);
        auto f=box.initial(rng,true),gauge=f,time=f,reflection=f;
        std::vector<Q> h(n*V);for(auto& q:h)q=rng.haar();
        auto at=[&](int t,int x,int y,int z){
            int j=slice::mod(t,n),w=(t-j)/n;
            return j*V+slice::mod(x+w*S*(c>=1),L)+L*slice::mod(y+w*S*(c==2),L)+L*L*slice::mod(z,L);
        };
        for(int t=0;t<n;++t)for(int z=0;z<L;++z)for(int y=0;y<L;++y)for(int x=0;x<L;++x)for(int mu=0;mu<4;++mu){
            int old=at(t,x,y,z),next=at(t+(mu==0),x+(mu==1),y+(mu==2),z+(mu==3));
            int e=2*(4*old+mu);
            slice::put(gauge,e,mul(mul(h[old],f[e]),inverse(h[next])));
            slice::put(time,e,f[2*(4*at(t+1,x,y,z)+mu)]);
            int r=at(-t-(mu==0),-x-(mu==1),-y-(mu==2),z);
            slice::put(reflection,e,f[2*(4*r+mu)+(mu!=3)]);
        }
        auto sm=ape.apply(f,4);auto main=reader.measure(box,sm),direct=reader.direct(box,sm);
        for(int i=0;i<8;++i)worst=std::max(worst,std::abs(main[i]-direct[i]));
        for(const auto& u:{gauge,time,reflection}){
            worst=std::max(worst,std::abs(box.action(f)-box.action(u)));
            auto other=reader.measure(box,ape.apply(u,4));
            for(int i=0;i<8;++i)worst=std::max(worst,std::abs(main[i]-other[i]));
        }
        if(n==6){
            Eight old{};odd::Reader legacy(L,c);
            auto count=legacy.scan(box,sm,{1,2},[&](int left,int right,const std::array<odd::Pair,3>& data){
                int flag=(data[1][0]*data[1][1]<0)+2*(data[2][0]*data[2][1]<0);
                old[flag]+=left*right;old[4+flag]+=1;
            });
            for(int i=0;i<8;++i)worst=std::max(worst,std::abs(main[i]-old[i]/count));
        }
        std::cout<<"N "<<n<<" seam "<<c<<" direct, gauge, crossed origins/reflection, old N6 "<<worst<<"\n";
    }
    if(worst>5e-9)throw std::logic_error("observable self-check");
}
}

int main(int argc,char** argv){
    using namespace deeper;
    if(argc==2&&std::string(argv[1])=="--check"){check();return 0;}
    if(argc!=7)return 2;
    int n=std::stoi(argv[1]),c=std::stoi(argv[2]),warm=std::stoi(argv[3]),count=std::stoi(argv[4]),id=std::stoi(argv[5]);
    auto seed=std::stoull(argv[6]);constexpr int stride=8,block=16;
    if((n!=8&&n!=10)||c<0||c>2||warm<0||count<=0||count%(stride*block))return 2;
    Random rng(seed);slice::Box box(L,n,S,c);Reader reader(n,c);smeared::SpatialAPE ape(L,n);
    auto f=box.initial(rng,seed%2);Eight sum{};double plaquette=0.;
    std::cout<<std::setprecision(16)<<"# L "<<L<<" N "<<n<<" beta "<<beta<<" seam "<<c<<" warm "<<warm
        <<" count "<<count<<" stride "<<stride<<" block "<<block<<" chain "<<id<<" seed "<<seed<<" hot "<<seed%2
        <<"\n# sweep plaquette w00 w10 w01 w11 p00 p10 p01 p11\n";
    for(int i=1;i<=warm+count;++i){
        box.sweep(f,beta,rng);int t=i-warm;if(t<=0||t%stride)continue;
        auto v=reader.measure(box,ape.apply(f,4));for(size_t j=0;j<v.size();++j)sum[j]+=v[j];
        plaquette+=box.action(f)/(6*V*n);
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<plaquette/block;plaquette=0;
        for(double& x:sum){std::cout<<' '<<x/block;x=0;}std::cout<<"\n";
    }
}
