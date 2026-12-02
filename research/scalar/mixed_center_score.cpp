// Namespace isolation makes the archived CLI and its public readout available unchanged.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
// The archived standalone main is never called inside this namespace.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
namespace archived {
#include "mixed_slice_smearing.cpp"
}
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

namespace center {
constexpr int L=6,N=4,V=L*L*L,b=2,s=2;
using archived::slice::Fields;
using archived::slice::Box;
using archived::slice::mod;
using archived::smeared::SpatialAPE;
struct Label {std::array<int,4> dx,dy;};

class Observer {
    int seam;
    std::vector<Label> labels;
    std::array<std::array<int,9>,V> shifted{};
    int qi(int x,int y) const {return mod(x,3)+3*mod(y,3);}
public:
    Observer(int c):seam(c) {
        for(int r=0;r<V;++r)for(int x=0;x<3;++x)for(int y=0;y<3;++y){
            int rx=r%L,ry=r/L%L,rz=r/(L*L);
            shifted[r][qi(x,y)]=mod(rx+s*x,L)+L*mod(ry+s*y,L)+L*L*rz;
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)
        for(int transpose=0;transpose<2;++transpose)for(int sx:{-1,1})for(int sy:{-1,1}){
            auto rotate=[=](int x,int y){return transpose?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y};};
            auto w=rotate(e%2-d%2,e/2-d/2);
            if(w[0]!=(c>=1)||w[1]!=(c==2))continue;
            Label label{};
            for(int k=0;k<4;++k){
                auto p=rotate(k%2-d%2,k/2-d/2);
                label.dx[k]=p[0];label.dy[k]=p[1];
            }
            labels.push_back(label);
            int sign=((d%2+d/2+e%2+e/2)%2)==0?1:-1;
            if(sign!=(c==1?-1:1))throw std::logic_error("wrong center sign");
        }
        if(labels.size()!=size_t(c==0?32:c==1?16:8))throw std::logic_error("corner normalization");
    }
    std::array<double,2> read(const Box& box,const Fields& u) const {
        std::array<std::array<double,9>,N> corr{};
        std::array<std::array<double,V>,N> face{};
        for(int i=1;i<=3;++i)for(int j=i+1;j<=3;++j){
            for(int t=0;t<N;++t){
                double mean=0.;
                for(int x=0;x<V;++x){face[t][x]=box.halftrace(u,t*V+x,i,j,s);mean+=face[t][x]/V;}
                for(auto& z:face[t])z-=mean;
            }
            for(int t=0;t<N;++t)for(int q=0;q<9;++q){
                double sum=0.;
                for(int x=0;x<V;++x)sum+=face[(t+b)%N][x]*face[t][shifted[x][q]];
                corr[t][q]+=sum/(3*V);
            }
        }
        std::array<double,2> output{};
        for(int t=0;t<N;++t)for(int dir:{-1,1})for(const auto& label:labels){
            int target=t+dir*b,period=(target-mod(target,N))/N;
            double h=0.;
            for(int k=0;k<4;++k){
                int q=qi(dir*label.dx[k]-period*(seam>=1),dir*label.dy[k]-period*(seam==2));
                h+=(k==0||k==3?1.:-1.)*corr[t][q];
            }
            double phi=h*h;output[0]+=phi;output[1]+=phi*phi;
        }
        for(auto& x:output)x/=2*N*labels.size();
        return output;
    }
#ifdef YM_CENTER_SCORE_EXTENDED_CHECK
    std::array<double,2> direct_even_powers(const Box& box,const Fields& u) const {
        // Even powers forget the overall sign of a reflected square. Its lower
        // anchor is forced on a shifted axis and takes two values on a fixed one.
        std::array<double,2> moments{};int combinations=0;
        for(int t=0;t<N;++t)for(int dir:{-1,1})
        for(int anchor_x=(seam>=1?0:-1);anchor_x<=0;++anchor_x)
        for(int anchor_y=(seam==2?0:-1);anchor_y<=0;++anchor_y){
            int target=t+dir*b,middle=mod(target,N),turn=(target-middle)/N;
            int x0=(dir==1?anchor_x:-anchor_x-1)-turn*(seam>=1);
            int y0=(dir==1?anchor_y:-anchor_y-1)-turn*(seam==2);
            double h=0.;
            for(int r=0;r<V;++r)for(int i=1;i<=3;++i)for(int j=i+1;j<=3;++j){
                double diff=0.;
                for(int dx=0;dx<2;++dx)for(int dy=0;dy<2;++dy){
                    int x=(r%L+s*(x0+dx)+4*L)%L;
                    int y=(r/L%L+s*(y0+dy)+4*L)%L;
                    int translated=x+L*y+L*L*(r/(L*L));
                    diff+=(dx==dy?1.:-1.)*box.halftrace(u,t*V+translated,i,j,s);
                }
                h+=box.halftrace(u,middle*V+r,i,j,s)*diff/(3*V);
            }
            double phi=h*h;moments[0]+=phi;moments[1]+=phi*phi;++combinations;
        }
        for(auto& x:moments)x/=combinations;
        return moments;
    }
#endif
    void check() const {
        using namespace archived;
        Random rng(352441+seam);
        Box box(L,N,s,seam); SpatialAPE ape(L,N);
        auto f=box.initial(rng,true);
        for(int k=0;k<7;++k){
            box.sweep(f,2.510363,rng);
            auto sm=ape.apply(f,4);
            auto m=read(box,sm);
            auto all=box.measure(sm);
            double old_phi=all[b][slice::F+7];
            if(std::abs(m[0]-old_phi)>2e-12 || m[1]<m[0]*m[0]-1e-17 || !(m[1]>0.))
                throw std::runtime_error("archival h-squared, fourth moment, or midpoint mismatch");
#ifdef YM_CENTER_SCORE_EXTENDED_CHECK
            auto direct=direct_even_powers(box,sm);
            for(int j=0;j<2;++j)if(std::abs(m[j]-direct[j])>5e-10*std::max(m[j],1e-20))
                throw std::runtime_error("independent raw-space fourth moment mismatch");
#endif
        }
        // h vanishes for spatially constant plaquette fields.
        Fields unit(8*N*V,identity);
        auto zero=read(box,unit);if(zero[0]!=0||zero[1]!=0)throw std::runtime_error("constant observable");
    }
};
}

int main(int argc,char** argv){
    using namespace center;
    if(argc==2&&std::string(argv[1])=="--check"){
        for(int c=0;c<3;++c)Observer(c).check();
        std::cout<<"all three short Wilson tori: actual four-corner h^2 agrees with the archived per-configuration readout\n";
        return 0;
    }
    if(argc!=7){std::cerr<<"seam warm measured stride saved_block seed\n";return 2;}
    int c=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),block=std::stoi(argv[5]);auto seed=std::stoull(argv[6]);
    if(c<0||c>2||warm<0||count<=0||stride<=0||block<=0||count%(stride*block))
        throw std::invalid_argument("invalid short-circle ensemble");
    Box box(L,N,s,c);SpatialAPE ape(L,N);Observer obs(c);archived::Random rng(seed);
    auto field=box.initial(rng,seed%2);
    std::cout<<std::setprecision(15)<<"# L 6 N 4 shift 2 b 2 side 2 beta 2.510363 alpha 0.4 steps 4 class "<<c
             <<" warm "<<warm<<" count "<<count<<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<"\n";
    double plaquette=0.;std::array<double,2> sums{};
    for(int step=1;step<=warm+count;++step){
        box.sweep(field,2.510363,rng);
        int t=step-warm;if(t<=0||t%stride)continue;
        auto result=obs.read(box,ape.apply(field,4));
        plaquette+=box.action(field)/(6*N*V);
        for(int k=0;k<2;++k)sums[k]+=result[k];
        if(t%(block*stride))continue;
        std::cout<<t<<' '<<plaquette/block<<' '<<sums[0]/block<<' '<<sums[1]/block<<'\n';
        plaquette=0.;sums={};
    }
}
