// Multiscalar measurements of the two actual endpoint slices.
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

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
namespace archive {
#include "mixed_volume_witness.cpp"
}
#pragma GCC diagnostic pop

namespace endpoint {
namespace original=archive::positive;
namespace slice=archive::previous::slice;
using APE=archive::previous::smeared::SpatialAPE;
using Field=original::seam::Field;
using Q=original::Q;
constexpr int count_features=4, count_moments=14;
using Features=std::array<double,count_features>;
using Moments=std::array<double,count_moments>;
int sign(int k){return k==0||k==3?1:-1;}
struct Placement{int left_sign,right_sign;std::array<std::array<int,4>,2> slots;};
struct Square{std::array<int,4> u,v,anchors;};

class Observer {
    int L,V,N,s,b,seam;
    std::vector<std::array<int,3>> ahead;
    std::vector<std::array<Square,3>> squares;
    std::vector<std::vector<int>> moved;
    std::vector<int> shifts;
    std::vector<Placement> placements;
    int shift(int x,int y)const{return slice::mod(x,L)+L*slice::mod(y,L);}
    int move(int r,int axis,int n) const {
        int stride=axis==0?1:(axis==1?L:L*L),coord=r/stride%L;
        return r+stride*(slice::mod(coord+n,L)-coord);
    }
    int slot(int t,int o,int q)const{return (N*t+o)*L*L+q;}
    int edge(int r,int axis)const{return 2*(4*r+axis+1);}
    std::array<int,4> path(int r,int i,int j) const {
        std::array<int,4> seq{};int n=0;
        for(int dir:{i,j})for(int k=0;k<s;++k){seq[n++]=edge(r,dir);r=ahead[r][dir];}
        return seq;
    }
    using Channels=std::array<std::vector<double>,7>;
    Channels channels(const Field& f)const{
        Channels data;for(auto& a:data)a.resize(N*V);
        for(int t=0;t<N;++t)for(int r=0;r<V;++r){
            int base=8*t*V;
            for(int plane=0;plane<3;++plane){
                const auto& q=squares[r][plane];
                Q u=f[base+q.u[0]],v=f[base+q.v[0]];
                for(int j=1;j<2*s;++j){
                    u=original::mul(u,f[base+q.u[j]]);v=original::mul(v,f[base+q.v[j]]);
                }
                double fundamental=original::dot(u,v);
                data[plane][t*V+r]=fundamental;data[plane+3][t*V+r]=(4*fundamental*fundamental-1)/3;
            }
        }
        for(int t=0;t<N;++t)for(int r=0;r<V;++r){
            double x=0;
            for(int j=0;j<3;++j)for(auto a:squares[r][j].anchors)x+=data[j][t*V+a];
            data[6][t*V+r]=x/12;
        }
        for(auto& arr:data)for(int t=0;t<N;++t){
            auto p=arr.begin()+t*V;double mean=std::accumulate(p,p+V,0.)/V;
            for(int r=0;r<V;++r)p[r]-=mean;
        }
        return data;
    }
public:
    Observer(int l,int c):L(l),V(l*l*l),N(l),s(l==6?2:1),b(l==3?1:2),seam(c),
        ahead(V),squares(V),moved(L*L,std::vector<int>(V)) {
        if((L!=3&&L!=5&&L!=6)||seam<0||seam>2)throw std::invalid_argument("box");
        for(int r=0;r<V;++r)for(int mu=0;mu<3;++mu)ahead[r][mu]=move(r,mu,1);
        for(int r=0;r<V;++r){
            int p=0;
            for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
                squares[r][p++]={path(r,i,j),path(r,j,i),
                    {r,move(r,i,-s),move(r,j,-s),move(move(r,i,-s),j,-s)}};
            }
        }
        for(int y=0;y<L;y+=s)for(int x=0;x<L;x+=s){
            int q=shift(x,y);shifts.push_back(q);
            for(int r=0;r<V;++r)moved[q][r]=move(move(r,0,x),1,y);
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)for(bool swap:{false,true})
        for(int sx:{-1,1})for(int sy:{-1,1}){
            auto rotate=[&](int k){int x=k%2-d%2,y=k/2-d/2;
                return std::array<int,2>{sx*(swap?y:x),sy*(swap?x:y)};};
            auto w=rotate(e);if(w[0]!=int(seam>=1)||w[1]!=int(seam==2))continue;
            for(int o=0;o<N;++o)for(int dir:{-1,1}){
                Placement p{sign(d),sign(e),{}};
                for(int k=0;k<4;++k){
                    auto a=rotate(k);
                    for(int side=0;side<2;++side){
                        int time=o+dir*(side?N-b:b),t=slice::mod(time,N),wrap=(time-t)/N;
                        p.slots[side][k]=slot(t,o,shift(s*(dir*a[0]-wrap*w[0]),s*(dir*a[1]-wrap*w[1])));
                    }
                }
                placements.push_back(p);
            }
        }
        if(placements.size()!=size_t(2*N*(seam==0?32:seam==1?16:8)))throw std::logic_error("orbit size");
    }
    Moments read(const Field& f)const{
        auto fields=channels(f);std::vector<std::array<double,3>> corr(N*N*L*L);
        for(int o=0;o<N;++o)for(int q:shifts){
            int t=(o+b)%N;
            auto& fw=corr[slot(t,o,q)];
            for(int j=0;j<7;++j){
                const auto& d=fields[j];double sum=0;
                for(int r=0;r<V;++r)sum+=d[t*V+r]*d[o*V+moved[q][r]];
                fw[j==6?2:j/3]+=sum/(j==6?V:3*V);
            }
            corr[slot(o,t,shift(-q%L,-q/L))]=fw;
        }
        Moments out{};
        for(const auto& p:placements){
            Features delta{};
            for(int end=0;end<2;++end){
                const auto& idx=p.slots[end];
                const auto &a=corr[idx[0]],&b1=corr[idx[1]],&c=corr[idx[2]],&d=corr[idx[3]];
                double direction=end?-1.:1.;
                for(int i=0;i<3;++i)delta[i]+=direction*(a[i]-b1[i]-c[i]+d[i]);
                delta[3]+=direction*(a[0]-b1[0]+c[0]-d[0])*(a[0]+b1[0]-c[0]-d[0]);
            }
            int col=4;
            for(int i=0;i<4;++i){
                out[i]+=(p.left_sign-p.right_sign)*delta[i];
                for(int j=i;j<4;++j)out[col++]+=delta[i]*delta[j];
            }
        }
        for(auto& a:out)a/=placements.size();
        return out;
    }
    // Pull back the spatial fields by the time generator or joint time/xy reversal.
    Field transport(const Field& f,bool reverse) const {
        Field g=f;
        auto reflect=[&](int t,int r){
            int x=-r%L-(t>0)*s*(seam>=1),y=-(r/L%L)-(t>0)*s*(seam==2);
            return slice::mod(-t,N)*V+shift(x,y)+L*L*(r/(L*L));
        };
        for(int t=0;t<N;++t)for(int r=0;r<V;++r)for(int i=0;i<3;++i){
            int site,parity=0;
            if(reverse){
                parity=i<2;site=reflect(t,parity?ahead[r][i]:r);
            }else{
                site=((t+1)%N)*V+r;
                if(t+1==N)site=move(move(r,0,s*(seam>=1)),1,s*(seam==2));
            }
            slice::put(g,edge(t*V+r,i),f[edge(site,i)^parity]);
        }
        return g;
    }
};

void check(){
    original::Random rng(5820173281);double worst=0,old_error=0;
    for(int l:{3,6,5})for(int c=0;c<3;++c){
        int v=l*l*l,s=l==6?2:1,steps=l==6?4:1;
        Field f(8*l*v);for(int e=0;e<int(f.size());e+=2)slice::put(f,e,rng.haar());
        Observer obs(l,c);APE ape(l,l);auto a=ape.apply(f,steps);auto m=obs.read(a);
        std::vector<Q> g(l*v);for(auto& q:g)q=rng.haar();Field gauged=f;
        for(int at=0;at<l*v;++at)for(int i=0;i<3;++i){
            int stride=i==0?1:(i==1?l:l*l),neighbor=at+stride*((at/stride)%l+1==l?1-l:1),e=2*(4*at+i+1);
            slice::put(gauged,e,original::mul(original::mul(g[at],f[e]),original::inverse(g[neighbor])));
        }
        for(const auto& other:{obs.transport(f,false),obs.transport(f,true),gauged}){
            auto cmp=obs.read(ape.apply(other,steps));
            for(int i=0;i<count_moments;++i)worst=std::max(worst,std::abs(cmp[i]-m[i]));
        }
        if(c!=1)for(int i=0;i<4;++i)if(m[i]!=0)throw std::logic_error("forbidden seam signal");
        if(l==5){
            auto prev=archive::volume::Probe(l,l,2,c).read(a);
            old_error=std::max({old_error,std::abs(m[0]-prev[2]),std::abs(m[4]-prev[3])});
        }else{
            slice::Box old(l,l,s,c);auto prev=archive::previous::smeared::read_matched(old,a,l);
            old_error=std::max({old_error,std::abs(m[0]-prev[2]),std::abs(m[4]-prev[3])});
        }
        std::cout<<"L "<<l<<" seam "<<c<<" sym "<<worst<<" archived "<<old_error<<"\n";
    }
    if(worst>3e-10||old_error>3e-10)throw std::logic_error("geometry, lift or score mismatch");
}

template<class Sweep>
void simulate(int l,int c,int warm,int count,int stride,int block,uint64_t seed,Field f,Sweep sweep){
    int s=l==6?2:1,b=l==3?1:2,steps=l==6?4:1;double beta=l==6?2.510363:2.299188;
    APE ape(l,l);Observer obs(l,c);Moments sum{};
    std::cout<<std::setprecision(15)<<"# L "<<l<<" N "<<l<<" beta "<<beta<<" shift "<<s<<" b "<<b
             <<" side "<<s<<" steps "<<steps<<" alpha 0.4 seam "<<c<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<"\n";
    std::cout<<"# sweep m0 m1 m2 m3 M00 M01 M02 M03 M11 M12 M13 M22 M23 M33\n";
    for(int sweepno=1;sweepno<=warm+count;++sweepno){
        sweep(f);int t=sweepno-warm;if(t<=0||t%stride)continue;
        Moments row=obs.read(ape.apply(f,steps));for(int j=0;j<count_moments;++j)sum[j]+=row[j];
        if(t%(stride*block))continue;
        std::cout<<t;for(auto& a:sum){std::cout<<' '<<a/block;a=0.;}std::cout<<'\n';
    }
}
}

int main(int argc,char** argv){
    using namespace endpoint;
    if(argc==2&&std::string(argv[1])=="--check"){check();return 0;}
    if(argc!=8)return 2;
    int l=std::stoi(argv[1]),c=std::stoi(argv[2]),warm=std::stoi(argv[3]),count=std::stoi(argv[4]),
        stride=std::stoi(argv[5]),block=std::stoi(argv[6]);auto seed=std::stoull(argv[7]);
    if((l!=3&&l!=5&&l!=6)||c<0||c>2||warm<0||count<=0||stride<=0||block<=0||count%(stride*block))return 2;
    if(l==5){
        original::seam::Geometry box(l,l,c==0?0:1);original::Random rng(seed);
        auto f=box.initial(seed%2,rng);
        simulate(l,c,warm,count,stride,block,seed,std::move(f),[&](Field& u){box.sweep(u,2.299188,c==2,rng);});
    }else{
        slice::Box box(l,l,l==6?2:1,c);archive::previous::Random rng(seed);
        auto f=box.initial(rng,seed%2);
        simulate(l,c,warm,count,stride,block,seed,std::move(f),[&](Field& u){box.sweep(u,l==6?2.510363:2.299188,rng);});
    }
}
