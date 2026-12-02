// Actual endpoints of the previously audited positive Wilson seam path.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
namespace positive {
#include "mixed_wilson_measure.cpp"
}
namespace previous {
#include "mixed_slice_smearing.cpp"
}
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

namespace volume {
using Field=positive::seam::Field;
using Moments=std::array<double,4>;
struct Placement {int d,e,left,right,origin;std::array<int,4> ql,qr;};
class Probe {
    int L,N,V,b,kind;
    std::vector<std::array<int,3>> spatial;
    std::vector<std::vector<int>> translate;
    std::vector<Placement> positions;
    int mod(int x,int n) const {int r=x%n;return r<0?r+n:r;}
    int qi(int x,int y) const {return mod(x,L)+L*mod(y,L);}
    int link(int t,int x,int i) const {return 2*(4*(t*V+x)+i);}
    int parity(int k) const {return k==0||k==3?1:-1;}
public:
    Probe(int l,int n,int lag,int c):L(l),N(n),V(l*l*l),b(lag),kind(c),
        spatial(V),translate(L*L,std::vector<int>(V)) {
        if(2*b+1!=N||N!=L||L<3||kind<0||kind>2)throw std::invalid_argument("odd matched box");
        for(int r=0;r<V;++r){
            int x=r%L,y=r/L%L,z=r/(L*L);
            spatial[r]={(x+1)%L+L*y+L*L*z,x+L*((y+1)%L)+L*L*z,x+L*y+L*L*((z+1)%L)};
            for(int dy=0;dy<L;++dy)for(int dx=0;dx<L;++dx)
                translate[qi(dx,dy)][r]=(x+dx)%L+L*((y+dy)%L)+L*L*z;
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)
        for(int swap=0;swap<2;++swap)for(int sx:{-1,1})for(int sy:{-1,1}){
            auto rotate=[=](int x,int y){return swap?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y};};
            auto w=rotate(e%2-d%2,e/2-d/2);
            if(w[0]!=(c>=1)||w[1]!=(c==2))continue;
            for(int t=0;t<N;++t)for(int dir:{-1,1}){
                int tl=t+dir*b,tr=t+dir*(N-b);
                Placement pos{parity(d),parity(e),mod(tl,N),mod(tr,N),t,{},{}};
                for(int k=0;k<4;++k){
                    auto a=rotate(k%2-d%2,k/2-d/2);
                    int wl=(tl-pos.left)/N,wr=(tr-pos.right)/N;
                    pos.ql[k]=qi(dir*a[0]-wl*w[0],dir*a[1]-wl*w[1]);
                    pos.qr[k]=qi(dir*a[0]-wr*w[0],dir*a[1]-wr*w[1]);
                }
                positions.push_back(pos);
            }
        }
        if(positions.size()!=size_t(2*N*(c==0?32:c==1?16:8)))throw std::logic_error("four-corner count");
    }
    Moments read(const Field& f) const {
        const int shifts=L*L;
        std::vector<double> corr(N*N*shifts),faces(N*V);
        auto slot=[&](int t,int ref,int q){return (t*N+ref)*shifts+q;};
        for(int i=1;i<=3;++i)for(int j=i+1;j<=3;++j){
            for(int t=0;t<N;++t){
                double mean=0.;
                for(int r=0;r<V;++r){
                    auto u=positive::mul(f[link(t,r,i)],f[link(t,spatial[r][i-1],j)]);
                    auto v=positive::mul(f[link(t,r,j)],f[link(t,spatial[r][j-1],i)]);
                    mean+=(faces[t*V+r]=positive::dot(u,v))/V;
                }
                for(int r=0;r<V;++r)faces[t*V+r]-=mean;
            }
            for(int source=0;source<N;++source){
                int target=(source+b)%N;
                for(int q=0;q<shifts;++q){
                    double y=0.;const auto& tr=translate[q];
                    for(int r=0;r<V;++r)y+=faces[target*V+r]*faces[source*V+tr[r]];
                    y/=3*V;
                    corr[slot(target,source,q)]+=y;
                    corr[slot(source,target,qi(-(q%L),-(q/L)))]+=y;
                }
            }
        }
        Moments m{};
        for(const Placement& pos:positions){
            double hl=0.,hr=0.;
            for(int k=0;k<4;++k){
                hl+=parity(k)*corr[slot(pos.left,pos.origin,pos.ql[k])];
                hr+=parity(k)*corr[slot(pos.right,pos.origin,pos.qr[k])];
            }
            m[0]+=.5*(pos.d*hl+pos.e*hr);m[1]+=.5*(hl*hl+hr*hr);
            m[2]+=(pos.d-pos.e)*(hl-hr);m[3]+=(hl-hr)*(hl-hr);
        }
        for(auto& x:m)x/=positions.size();
        return m;
    }
#ifdef YM_VOLUME_WITNESS_DIRECT_CHECK
    // Lift time to the integer cover. Compute each four-corner word directly
    // on both slices, without the correlation cache or the placement table.
    Moments read_direct(const Field& f) const {
        std::vector<double> p(N*V*3);
        auto site=[&](int x,int y,int z){return mod(x,L)+L*(mod(y,L)+L*mod(z,L));};
        for(int t=0;t<N;++t)for(int r=0;r<V;++r){
            int plane=0;
            for(int i=1;i<=3;++i)for(int j=i+1;j<=3;++j){
                auto a=positive::mul(f[link(t,r,i)],f[link(t,spatial[r][i-1],j)]);
                auto z=positive::mul(f[link(t,r,j)],f[link(t,spatial[r][j-1],i)]);
                p[3*(t*V+r)+plane++]=positive::dot(a,z);
            }
        }
        Moments m{};int count=0;
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)
        for(int a:{-1,1})for(int z:{-1,1})for(bool exchange:{false,true}){
            auto rotation=[&](int q,int target){
                int x=q%2-target%2,y=q/2-target/2;
                return exchange?std::array<int,2>{a*y,z*x}:std::array<int,2>{a*x,z*y};
            };
            auto w=rotation(e,d);
            if(w[0]!=(kind>=1)||w[1]!=(kind==2))continue;
            for(int t=0;t<N;++t)for(int s:{-1,1}){
                auto word=[&](int distance){
                    int time=t+s*distance,layer=mod(time,N),winding=(time-layer)/N;
                    double sum=0.;
                    for(int r=0;r<V;++r){
                        int x=r%L,y=r/L%L,z0=r/(L*L);
                        int cur=layer*V+site(x+winding*w[0],y+winding*w[1],z0);
                        for(int k=0;k<4;++k){
                            auto offset=rotation(k,d);
                            int ref=t*V+site(x+s*offset[0],y+s*offset[1],z0);
                            for(int j=0;j<3;++j)sum+=parity(k)*p[3*cur+j]*p[3*ref+j];
                        }
                    }
                    return sum/(3*V);
                };
                double l=word(b),r=word(N-b),v=l-r;
                m[0]+=(parity(d)*l+parity(e)*r)/2;m[1]+=(l*l+r*r)/2;
                m[2]+=(parity(d)-parity(e))*v;m[3]+=v*v;++count;
            }
        }
        for(double& v:m)v/=count;
        return m;
    }
#endif
};
void check(){
    positive::Random rng(8161083);
    for(int l:{3,5})for(int c=0;c<3;++c){
        int v=l*l*l;positive::seam::Geometry geo(l,l,c==0?0:1);
        if(l==5&&c!=1)geo.check(rng);
        auto f=geo.initial(true,rng),g=f;
        auto near=[&](double a,double b){if(std::abs(a-b)>2e-9)throw std::runtime_error("endpoint or observer self-check");};
        near(geo.action(f,c==2),geo.direct(f,c==2));
        previous::smeared::SpatialAPE ape(l,l);Probe probe(l,l,l/2,c);
        auto primary=probe.read(ape.apply(f,1));
#ifdef YM_VOLUME_WITNESS_DIRECT_CHECK
        auto lifted=probe.read_direct(ape.apply(f,1));
        for(int k=0;k<4;++k)near(primary[k],lifted[k]);
#endif
        if(l==3){
            previous::slice::Box old(l,l,1,c);
            auto control=previous::smeared::read_matched(old,ape.apply(f,1),l);
            for(int k=0;k<4;++k)near(primary[k],control[k]);
        }
        std::vector<positive::Q> a(l*v);for(auto& x:a)x=rng.haar();
        for(int t=0;t<l;++t)for(int r=0;r<v;++r)for(int j=1;j<=3;++j){
            int z=t*v+r,d=j==1?1:j==2?l:l*l;
            int next=z+d*((r/d)%l==l-1?1-l:1),e=2*(4*z+j);
            positive::seam::put(g,e,positive::mul(positive::mul(a[z],f[e]),positive::inverse(a[next])));
        }
        auto transformed=probe.read(ape.apply(g,1));
        for(int k=0;k<4;++k)near(primary[k],transformed[k]);
        if(c!=1)near(primary[2],0.);
    }
}
}
int main(int argc,char** argv){
    if(argc==2 && std::string(argv[1])=="--check"){volume::check();std::cout<<"all endpoints, staples, gauge invariance and archival L=3 readout verified\n";return 0;}
    if(argc!=7){std::cerr<<"seam warm count stride block seed\n";return 2;}
    constexpr int l=5;constexpr double beta=2.299188;
    int c=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]),block=std::stoi(argv[5]);
    auto seed=std::stoull(argv[6]);
    if(c<0||c>2||warm<0||count<=0||stride<=0||block<=0||count%(block*stride))throw std::invalid_argument("incomplete batch");
    positive::seam::Geometry geo(l,l,c==0?0:1);positive::Random rng(seed);auto field=geo.initial(seed%2,rng);
    previous::smeared::SpatialAPE ape(l,l);volume::Probe probe(l,l,2,c);
    std::cout<<std::setprecision(13)<<"# L 5 N 5 beta 2.299188 shift 1 side 1 b 2 alpha 0.4 steps 1 class "<<c
             <<" seed "<<seed<<" hot "<<seed%2<<" warm "<<warm<<" count "<<count<<" stride "<<stride<<" block "<<block<<"\n";
    double p=0.;volume::Moments sum{};
    for(int it=1;it<=warm+count;++it){
        geo.sweep(field,beta,c==2,rng);
        int t=it-warm;if(t<=0||t%stride)continue;
        auto vals=probe.read(ape.apply(field,1));for(int k=0;k<4;++k)sum[k]+=vals[k];
        p+=geo.action(field,c==2)/geo.nfaces();
        if(t%(block*stride))continue;
        std::cout<<t<<' '<<p/block;p=0;
        for(auto& x:sum){std::cout<<' '<<x/block;x=0.;}std::cout<<'\n';
    }
}
