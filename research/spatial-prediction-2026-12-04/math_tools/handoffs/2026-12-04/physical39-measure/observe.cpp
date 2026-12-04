#define RECT_OBSERVER_LIBRARY
#include "transverse-observer.hpp"
#define REST_PAIR_LIBRARY
#include "../rest-pair/mirror.cpp"
#include "../paired-prefix/field.hpp"

namespace three39 {
using namespace mirror;
constexpr int words=3, draws=8;
using Triple=std::array<Three,words>;
using Series=std::array<Triple,nt>;
using Row=std::array<double,60>;

double pair(const Three& a,const Three& b) {
    double out=0;
    for(int k=0;k<3;++k) out+=a[k]*b[k]/3;
    return out;
}

void fill(const Geometry& geo,const Lattice& box,const Field& field,int offset,
          Series& bare,Series& integrated) {
    const auto loops=rect::observe(geo,box,field);
    for(int t=0;t<nt;++t) {
        const auto& z=loops[t];
        for(int k=0;k<3;++k) {
            bare[t][0][k]=z[0][k];
            bare[t][1][k]=z[1][k]-(17./16)*z[0][k];
            bare[t][2][k]=z[5][k];
            integrated[t][0][k]=z[2][k];
            integrated[t][1][k]=z[4][k]-(17./16)*z[3][k];
            integrated[t][2][k]=z[6][k];
        }
        for(auto* row:{&bare[t],&integrated[t]}) for(auto& item:*row) {
            const double m=(item[0]+item[1]+item[2])/3;
            for(auto& x:item)x-=m;
        }
        if(t%width==offset)integrated[t]=bare[t];
    }
}

void estimate(const Series& x,int offset,int side,Row& r,int where) {
    const std::array<Three,2> c={Three{0.,-1./20,1.},
        Three{(side==4?13.:17.)/4096,(side==4?-842.:-659.)/4096,1.}};
    for(int block=0;block<blocks;++block) {
        const int b=offset+width*block;
        // Distinct interiors flank the conditioning wall, including j=6.
        for(int j=1;j<=6;++j) for(int k=0;k<words;++k) {
            const int left=j/2, right=j-left;
            for(int sign:{-1,1}) {
                const int a=wrap(b+sign*left),h=wrap(b-sign*right);
                r[where+3*(j-1)+k]+=(pair(x[a][0],x[h][k])+pair(x[a][k],x[h][0]))/(4*blocks);
            }
        }
        for(int s=0;s<2;++s) {
            Three left{}, right{};
            for(int j=1;j<=3;++j)for(int k=0;k<3;++k) {
                left[k]+=c[s][j-1]*x[wrap(b-j)][0][k];
                right[k]+=c[s][j-1]*x[wrap(b+j)][0][k];
            }
            r[where+18+s]+=pair(left,right)/blocks;
        }
    }
}

Row measure(const Geometry& geo,const Lattice& box,const Field& parent,int chain,int frame) {
    const int offset=(chain+frame)%width;
    Field f=parent;
    const auto key=792815340621859ULL+paired::stream_offset(geo.l,chain)+1000ULL*frame;
    std::deque<Random> streams;
    for(int b=0;b<blocks;++b)streams.emplace_back(mix(key+b));
    Series sums{},bare{},curr{};
    Row result{};
    for(int d=0;d<draws;++d) {
        if(d)update(f,box,geo.v,offset,streams);
        fill(geo,box,f,offset,bare,curr);
        for(int t=0;t<nt;++t) {
            for(int k=0;k<words;++k) {
                // Zero-lag costs in volume normalization. Keep the true bare products.
                result[40+k]+=pair(bare[t][0],bare[t][k])/(nt*draws);
                result[43+k]+=pair(bare[t][k],bare[t][k])/(nt*draws);
                for(int a=0;a<3;++a)sums[t][k][a]+=curr[t][k][a]/draws;
            }
        }
        if(d==0) {
            estimate(curr,offset,geo.l,result,20);
            for(int j=0;j<=2;++j)for(int t=0;t<nt;++t)for(int k=0;k<words;++k)
                result[46+3*j+k]+=pair(bare[t][k],bare[wrap(t+j)][0])/(2*nt)
                                    +pair(bare[t][k],bare[wrap(t-j)][0])/(2*nt);
            for(int t=0;t<nt;++t)for(int k=0;k<words;++k)
                // Explicit integration at both separated ends in the unmodified field.
                result[55+k]+=pair(curr[t][k],curr[wrap(t+3)][0])/nt;
        }
    }
    estimate(sums,offset,geo.l,result,0);
    const auto id=paired::field_id(parent);
    result[58]=id[0];result[59]=id[1];
    return result;
}
}
int main(int argc,char** argv) {
    using namespace three39;
    if(argc!=5)return 2;
    const int side=std::stoi(argv[1]),chain=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    const bool anchor=std::string(argv[4])=="anchor";
    if((side!=4&&side!=6)||chain<0||chain>=24||frames<1||frames>24||
       (!anchor && std::string(argv[4])!="fresh"))return 2;
    Geometry geo(side);Lattice box(side,nt,true);
    Random rng((anchor?paired::outer_seed:681924130527841ULL)+paired::stream_offset(side,chain));
    Field f=box.initialize(rng,chain%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<5;++j)box.sweep(f,beta,rng);
        const auto row=measure(geo,box,f,chain,i);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
