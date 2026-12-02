// Paired reads of the unchanged positive 5^4 Wilson endpoints.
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

// Include the archived implementation in its own namespace. Its independent
// direct time-cover reader is used only in the geometry and raw-read checks.
#ifndef YM_VOLUME_WITNESS_DIRECT_CHECK
#define YM_VOLUME_WITNESS_DIRECT_CHECK
#endif
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
namespace archive {
#include "mixed_volume_witness.cpp"
}
#pragma GCC diagnostic pop

namespace paired {
namespace wilson=archive::positive;
using Field=wilson::seam::Field;
constexpr int L=5, N=5, V=L*L*L, b=2, shift_count=L*L;
constexpr double beta=2.299188, pi=3.14159265358979323846;
using Slice=std::array<double,V>;
using Planes=std::array<std::array<Slice,N>,3>;
using Moments=std::array<double,9>;
using Cache=std::array<double,N*N*shift_count>;

int mod(int x) {return (x%L+L)%L;}
int site(int x,int y,int z) {return mod(x)+L*(mod(y)+L*mod(z));}
int shift(int x,int y) {return mod(x)+L*mod(y);}
int slot(int layer,int ref,int q) {return (layer*N+ref)*shift_count+q;}
int sign(int c) {return (c==0||c==3)?1:-1;}
double p2(int n) {return 4*std::pow(std::sin(pi*n/L),2);}

class Heat {
    std::array<std::array<std::array<int,L>,V>,3> neighbors{};
    std::array<double,L> kernel{};
    double scale=std::exp(.5*(2*p2(1)));
public:
    Heat() {
        for(int r=0;r<V;++r)for(int d=0;d<L;++d) {
            int x=r%L,y=r/L%L,z=r/(L*L);
            neighbors[0][r][d]=site(x+d,y,z);
            neighbors[1][r][d]=site(x,y+d,z);
            neighbors[2][r][d]=site(x,y,z+d);
        }
        for(int d=0;d<L;++d)for(int n=0;n<L;++n)
            kernel[d]+=std::exp(-.5*p2(n))*std::cos(2*pi*n*d/L)/L;
    }
    Slice apply(const Slice& spatial) const {
        Slice a=spatial,out{};
        for(const auto& axis:neighbors) {
            for(int r=0;r<V;++r) {
                const auto& neighbor=axis[r];
                out[r]=kernel[0]*a[r]+kernel[1]*(a[neighbor[1]]+a[neighbor[L-1]])
                                     +kernel[2]*(a[neighbor[2]]+a[neighbor[L-2]]);
            }
            a=out;
        }
        for(double& value:a) value*=scale;
        return a;
    }
};

struct Placement {
    int left_sign,right_sign;
    std::array<std::array<int,4>,2> slots{};
};

class Probe {
    Heat heat;
    std::array<std::array<int,V>,shift_count> translate{};
    std::array<std::array<int,V>,3> next{};
    std::vector<Placement> plans;
    static int link(int t,int r,int axis) {return 2*(4*(t*V+r)+1+axis);}
public:
    explicit Probe(int seam) {
        if(seam<0||seam>2)throw std::invalid_argument("three physical seams");
        for(int r=0;r<V;++r) {
            int x=r%L,y=r/L%L,z=r/(L*L);
            for(int q=0;q<shift_count;++q) translate[q][r]=site(x+q%L,y+q/L,z);
            next[0][r]=site(x+1,y,z);
            next[1][r]=site(x,y+1,z);
            next[2][r]=site(x,y,z+1);
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)
        for(bool swap:{false,true})for(int sx:{-1,1})for(int sy:{-1,1}) {
            auto rotation=[&](int k) {
                int x=k%2-d%2,y=k/2-d/2;
                return std::array<int,2>{sx*(swap?y:x),sy*(swap?x:y)};
            };
            auto w=rotation(e);
            if(w[0]!=int(seam>=1)||w[1]!=int(seam==2))continue;
            for(int t=0;t<N;++t)for(int direction:{-1,1}) {
                Placement plan{sign(d),sign(e),{}};
                for(int end=0;end<2;++end) {
                    int time=t+direction*(end==0?b:N-b),layer=mod(time);
                    int winding=(time-layer)/N;
                    for(int k=0;k<4;++k) {
                        auto a=rotation(k);
                        plan.slots[end][k]=slot(layer,t,shift(direction*a[0]-winding*w[0],
                                                              direction*a[1]-winding*w[1]));
                    }
                }
                plans.push_back(plan);
            }
        }
        if(plans.size()!=size_t(2*N*(seam==0?32:seam==1?16:8)))
            throw std::logic_error("incorrect number of signed cover placements");
    }
    Planes scalar_planes(const Field& configuration) const {
        Planes planes{};
        int plane=0;
        for(int i=0;i<3;++i)for(int j=i+1;j<3;++j,++plane)for(int t=0;t<N;++t) {
            auto& current=planes[plane][t];
            for(int r=0;r<V;++r) {
                auto a=wilson::mul(configuration[link(t,r,i)],configuration[link(t,next[i][r],j)]);
                auto z=wilson::mul(configuration[link(t,r,j)],configuration[link(t,next[j][r],i)]);
                current[r]=wilson::dot(a,z);
            }
            double mean=std::accumulate(current.begin(),current.end(),0.)/V;
            for(double& x:current)x-=mean;
        }
        return planes;
    }
    Moments read(const Planes& raw) const {
        std::array<Cache,2> cached{};
        for(const auto& plane:raw) {
            std::array<Slice,N> smooth;
            for(int t=0;t<N;++t) smooth[t]=heat.apply(plane[t]);
            for(int source=0;source<N;++source) {
                int target=(source+b)%N;
                for(int q=0;q<shift_count;++q) {
                    const auto& translation=translate[q];
                    double raw_pair=0.,filter_pair=0.;
                    for(int r=0;r<V;++r) {
                        int s=translation[r];
                        raw_pair+=plane[target][r]*plane[source][s];
                        filter_pair+=smooth[target][r]*smooth[source][s];
                    }
                    int forward=slot(target,source,q),reverse=slot(source,target,shift(-(q%L),-(q/L)));
                    double raw_value=raw_pair/(3*V),filter_value=filter_pair/(3*V);
                    cached[0][forward]+=raw_value; cached[0][reverse]+=raw_value;
                    cached[1][forward]+=filter_value; cached[1][reverse]+=filter_value;
                }
            }
        }
        Moments sums{};
        for(const auto& plan:plans) {
            double delta[2];
            for(int feature=0;feature<2;++feature) {
                double h[2]{};
                for(int end=0;end<2;++end) {
                    const auto& s=plan.slots[end];const auto& corr=cached[feature];
                    h[end]=corr[s[0]]-corr[s[1]]-corr[s[2]]+corr[s[3]];
                }
                delta[feature]=h[0]-h[1];
                auto offset=4*feature;
                sums[offset]+=.5*(plan.left_sign*h[0]+plan.right_sign*h[1]);
                sums[offset+1]+=.5*(h[0]*h[0]+h[1]*h[1]);
                sums[offset+2]+=(plan.left_sign-plan.right_sign)*delta[feature];
                sums[offset+3]+=delta[feature]*delta[feature];
            }
            sums[8]+=delta[0]*delta[1];
        }
        for(double& x:sums)x/=plans.size();
        return sums;
    }
};

void require_near(double a,double b,double tolerance=3e-11) {
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>tolerance)throw std::runtime_error("readout cross-check failed");
}

void check() {
    wilson::Random rng(663129671);
    archive::previous::smeared::SpatialAPE ape(L,N);
    Heat heat;
    for(int x=0;x<L;++x)for(int y=0;y<L;++y)for(int z=0;z<L;++z) {
        double weight=std::exp(-.5*(p2(x)+p2(y)+p2(z)-2*p2(1)));
        Slice mode{};
        for(int r=0;r<V;++r)mode[r]=std::cos(.283+2*pi*(x*(r%L)+y*(r/L%L)+z*(r/(L*L)))/L);
        auto transformed=heat.apply(mode);
        for(int r=0;r<V;++r)require_near(transformed[r],weight*mode[r]);
    }
    for(int seam=0;seam<3;++seam) {
        Probe probe(seam);
        archive::volume::Probe old(L,N,b,seam);
        wilson::seam::Geometry geometry(L,N,seam==0?0:1);
        auto field=geometry.initial(true,rng);
        for(int iteration=0;iteration<3;++iteration) {
            geometry.sweep(field,beta,seam==2,rng);auto smeared=ape.apply(field,1);
            auto got=probe.read(probe.scalar_planes(smeared));
            auto previous=old.read(smeared),lifted=old.read_direct(smeared);
            for(int j=0;j<4;++j) {require_near(got[j],previous[j]);require_near(got[j],lifted[j]);}
            if(seam!=1) {require_near(got[2],0.);require_near(got[6],0.);}
            auto changed=field; std::array<wilson::Q,N*V> gauge;
            for(auto& q:gauge)q=rng.haar();
            for(int t=0;t<N;++t)for(int r=0;r<V;++r)for(int j=0;j<3;++j) {
                int h=j==0?1:j==1?L:L*L;
                int to=r+h*((r/h)%L==L-1?1-L:1),e=2*(4*(t*V+r)+1+j);
                wilson::seam::put(changed,e,wilson::mul(wilson::mul(gauge[t*V+r],field[e]),wilson::inverse(gauge[t*V+to])));
            }
            auto rotated=probe.read(probe.scalar_planes(ape.apply(changed,1)));
            for(int j=0;j<9;++j)require_near(got[j],rotated[j]);
        }
        for(std::array<int,3> n: {std::array<int,3>{1,1,0},{1,2,0},{1,1,2},{0,1,2}}) {
            Planes modes{};
            for(int t=0;t<N;++t)for(int r=0;r<V;++r)for(int a=0;a<3;++a)
                modes[a][t][r]=(1+.1*t)*std::cos(.71*t*t+.27*a+2*pi*(n[0]*(r%L)+n[1]*(r/L%L)+n[2]*(r/(L*L)))/L);
            auto m=probe.read(modes);
            double weight=std::exp(-(p2(n[0])+p2(n[1])+p2(n[2])-2*p2(1)));
            for(int j=0;j<4;++j)require_near(m[4+j],m[j]*((j==0||j==2)?weight:weight*weight));
            require_near(m[8],weight*m[3]);
            if(n[0]==0)for(double q:m)require_near(q,0.);
        }
    }
    std::cout<<"125 Fourier multipliers, individual modes and cross moment, three seams, local gauge and old raw per configuration passed\n";
}
}

int main(int argc,char** argv) {
    using namespace paired;
    if(argc==2&&std::string(argv[1])=="--check") {check();return 0;}
    if(argc!=7) {std::cerr<<"seam warm sweeps stride block seed\n";return 2;}
    int seam=std::stoi(argv[1]),warm=std::stoi(argv[2]),sweeps=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),block=std::stoi(argv[5]);auto seed=std::stoull(argv[6]);
    if(warm<0||sweeps<=0||stride<=0||block<=0||sweeps%(stride*block))throw std::invalid_argument("incomplete blocks");
    Probe probe(seam);wilson::Random rng(seed);wilson::seam::Geometry geometry(L,N,seam==0?0:1);
    auto field=geometry.initial(seed%2,rng);archive::previous::smeared::SpatialAPE ape(L,N);
    std::cout<<std::setprecision(14)<<"# L 5 N 5 beta 2.299188 shift 1 side 1 b 2 alpha 0.4 steps 1 m0a 1 class "
             <<seam<<" seed "<<seed<<" hot "<<seed%2<<" warm "<<warm<<" count "<<sweeps<<" stride "<<stride<<" block "<<block<<"\n";
    double plaquette=0.;Moments sums{};
    for(int it=1;it<=warm+sweeps;++it) {
        geometry.sweep(field,beta,seam==2,rng);
        int t=it-warm;
        if(t<=0||t%stride)continue;
        auto values=probe.read(probe.scalar_planes(ape.apply(field,1)));
        for(size_t j=0;j<sums.size();++j)sums[j]+=values[j];
        plaquette+=geometry.action(field,seam==2)/geometry.nfaces();
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<plaquette/block;plaquette=0.;
        for(double& x:sums){std::cout<<' '<<x/block;x=0.;}
        std::cout<<'\n';
    }
}
