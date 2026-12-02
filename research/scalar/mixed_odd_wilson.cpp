// Matched SU(2) Wilson endpoints with shifts (x,y,x) of cyclic order three.
#define YM_MIXED_APE_LIBRARY
#include "mixed_slice_smearing.cpp"

namespace odd {
struct Placement {
    int left, right;
    std::array<int,8> x{}, y{};
};
using Pair=std::array<double,2>;

int parity(int label) {
    return (__builtin_popcount(static_cast<unsigned>(label)) % 2) ? -1 : 1;
}
int xstep(int label) {return (label & 1) + ((label >> 2) & 1);}
int ystep(int label) {return (label >> 1) & 1;}
int slot(int x,int y) {return slice::mod(x,3) + 3*slice::mod(y,3);}

class Reader {
    int length, volume, side, seam;
    std::vector<Placement> placements;
    std::vector<std::array<int,9>> moves;
public:
    Reader(int l,int c):length(l),volume(l*l*l),side(l/3),seam(c),moves(volume) {
        for(int i=0;i<volume;++i)for(int x=0;x<3;++x)for(int y=0;y<3;++y)
            moves[i][slot(x,y)] = slice::mod(i%l+x*side,l)
                + l*slice::mod(i/l%l+y*side,l) + l*l*(i/(l*l));
        for(int d=0;d<8;++d)for(int e=0;e<8;++e)
        for(bool swapped:{false,true})for(int sx:{-1,1})for(int sy:{-1,1}) {
            auto rotate=[=](int x,int y) {
                return std::array<int,2>{sx*(swapped?y:x),sy*(swapped?x:y)};
            };
            auto w=rotate(xstep(e)-xstep(d),ystep(e)-ystep(d));
            if(slot(w[0],w[1])!=slot(c>=1,c==2)) continue;
            Placement p{parity(d),parity(e)};
            for(int j=0;j<8;++j) {
                auto q=rotate(xstep(j)-xstep(d),ystep(j)-ystep(d));
                p.x[j]=q[0];p.y[j]=q[1];
            }
            placements.push_back(p);
        }
        const std::array<std::size_t,3> counts{96,64,40};
        if(placements.size()!=counts.at(c)) throw std::logic_error("seam multiplicities");
        int signs=0;
        for(const auto& p:placements) signs+=p.left*p.right;
        // Numerators on the three seams are proportional to (3,-6,3).
        const std::array<int,3> signed_counts{96,-48,24};
        if(signs!=signed_counts.at(c)) throw std::logic_error("signed weights");
    }

    template<class Visitor>
    std::size_t scan(const slice::Box& box,const slice::Fields& field,
                     const std::vector<int>& lags,Visitor visit) const {
        std::array<bool,3> seen{};
        for(int lag:lags) {
            if(lag<1 || lag>=int(seen.size()) || 2*lag>=length || seen[lag])
                throw std::invalid_argument("distinct pre-center lags required");
            seen[lag]=true;
        }
        std::vector<std::array<double,9>> cross(length*length);
        for(int i=1;i<4;++i)for(int j=i+1;j<4;++j) {
            std::vector<double> loops(length*volume);
            for(int t=0;t<length;++t) {
                double avg=0.;
                for(int v=0;v<volume;++v) {
                    auto& loop=loops[t*volume+v];
                    loop=box.halftrace(field,t*volume+v,i,j,side);avg+=loop/volume;
                }
                for(int v=0;v<volume;++v)loops[t*volume+v]-=avg;
            }
            for(int lag:lags)for(int o=0;o<length;++o) {
                int t=(o+lag)%length;
                for(int y=0;y<3;++y)for(int x=0;x<3;++x) {
                    const int q=slot(x,y);
                    double sum=0.;
                    for(int v=0;v<volume;++v)
                        sum+=loops[t*volume+v]*loops[o*volume+moves[v][q]];
                    cross[t*length+o][q]+=sum/(3*volume);
                    cross[o*length+t][slot(-x,-y)]+=sum/(3*volume);
                }
            }
        }
        for(int o=0;o<length;++o)for(int direction:{-1,1})for(const auto& p:placements) {
            auto h=[&](int lag) {
                int lifted=o+direction*lag,t=slice::mod(lifted,length);
                int period=(lifted-t)/length;
                double sum=0.;
                for(int j=0;j<8;++j) {
                    const int q=slot(direction*p.x[j]-period*(seam>=1),
                                     direction*p.y[j]-period*(seam==2));
                    sum+=parity(j)*cross[t*length+o][q];
                }
                return sum;
            };
            std::array<Pair,3> values{};
            for(int lag:lags)values[lag]={h(lag),h(length-lag)};
            visit(p.left,p.right,values);
        }
        return 2*length*placements.size();
    }
    template<class Visitor>
    std::size_t walk(const slice::Box& box,const slice::Fields& field,Visitor visit) const {
        return scan(box,field,{side},[&](int left,int right,const std::array<Pair,3>& values) {
            visit(left,right,values[side][0],values[side][1]);
        });
    }
    Pair measure(const slice::Box& box,const slice::Fields& field) const {
        Pair moments{};
        auto count=walk(box,field,[&](int left,int right,double x,double y) {
            const double difference=x-y;
            moments[0]+=(left-right)*difference;
            moments[1]+=difference*difference;
        });
        for(double& m:moments) m/=count;
        return moments;
    }
};
}

#ifndef YM_ODD_WILSON_LIBRARY
int main(int argc,char** argv) {
    if(argc!=7) {std::cerr<<"L seam warm count stride seed\n";return 2;}
    const int l=std::stoi(argv[1]),c=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    const int count=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    const auto seed=std::stoull(argv[6]);
    if((l!=3 && l!=6) || c<0 || c>2 || warm<0 || stride<1 || count<1 || count%(8*stride))
        throw std::invalid_argument("matched lattice and complete blocks required");
    const double beta=l==3?2.299188:2.510363;
    slice::Box box(l,l,l/3,c);
    smeared::SpatialAPE smooth(l,l);
    odd::Reader reader(l,c);
    Random rng(seed);
    auto field=box.initial(rng,seed%2);
    std::cout<<std::setprecision(14)<<"# L "<<l<<" seam "<<c<<" warm "<<warm
             <<" count "<<count<<" stride "<<stride<<" seed "<<seed<<" beta "<<beta<<"\n";
    std::array<double,3> block{};
    for(int i=1;i<=warm+count;++i) {
        box.sweep(field,beta,rng);
        const int t=i-warm;
        if(t<=0 || t%stride)continue;
        auto values=reader.measure(box,smooth.apply(field,l==3?1:4));
        block[0]+=box.action(field)/(6.*l*l*l*l);
        block[1]+=values[0];block[2]+=values[1];
        if(t%(8*stride))continue;
        std::cout<<t;
        for(double& x:block){std::cout<<' '<<x/8;x=0.;}
        std::cout<<"\n";
    }
}
#endif
