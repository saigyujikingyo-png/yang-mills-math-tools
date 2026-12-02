// Spatially resolved equal-time and three-step shear on the frozen 4^3 x 12 ensemble.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"

namespace fifth {
constexpr int length=4, time=12, volume=length*length*length;
constexpr double beta=2.299188;

int next(int site,int axis) {
    const int stride=axis==0 ? volume : axis==1 ? 1 : axis==2 ? length : length*length;
    const int extent=axis==0 ? time : length;
    return site+stride*((site/stride)%extent==extent-1 ? 1-extent : 1);
}
}

using Triple = std::array<double,3>;
using SheetSignal = std::array<Triple,fifth::volume*fifth::time>;

SheetSignal local_shear(const boundary::Field& field) {
    SheetSignal electric{}, magnetic{}, shear{};
    for(int s=0;s<fifth::volume*fifth::time;++s) {
        for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
            double face = dot(mul(field[4*s+i],field[4*fifth::next(s,i)+j]),
                              mul(field[4*s+j],field[4*fifth::next(s,j)+i]));
            if(i==0) electric[s][j-1]=face;
            else magnetic[s][5-i-j]=face;
        }
    }
    for(int s=0;s<fifth::volume*fifth::time;++s) {
        for(int i=0;i<3;++i)
            shear[s][i]=electric[s][i]-(magnetic[s][i]+magnetic[fifth::next(s,0)][i])/2;
        const auto& u=shear[s];
        double mean=(u[0]+u[1]+u[2])/3;
        for(double& x:shear[s]) x-=mean;
    }
    return shear;
}

#ifndef YM_SHEAR_CANCEL_OBSERVER_NO_MAIN
#ifndef YM_SHEAR_CANCEL_OBSERVER_NO_MAIN
int main(int argc,char** argv) {
    if(argc!=7) throw std::invalid_argument("chain frames warmup stride seed inner");
    int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    int inner=std::stoi(argv[6]);
    if(chain<0 || frames<1 || warm<0 || stride<1 || inner<0) throw std::invalid_argument("invalid schedule");
    boundary::Lattice lattice(fifth::length,fifth::time,true);
    Random rng(std::stoull(argv[5])+1000003ULL*chain);
    Random first(std::stoull(argv[5])+97837ULL+1900283ULL*chain);
    Random second(std::stoull(argv[5])+91827364573ULL+2129929ULL*chain);
    auto field=lattice.initialize(rng,chain%2!=0);
    for(int i=0;i<warm;++i) lattice.sweep(field,fifth::beta,rng);
    for(int f=0;f<frames;++f) {
        for(int k=0;k<stride;++k) lattice.sweep(field,fifth::beta,rng);
        auto values=local_shear(field);
        static_assert(sizeof(values)==sizeof(double)*fifth::time*fifth::volume*3);
        std::cout.write(reinterpret_cast<const char*>(values.data()),sizeof(values));
        if(inner>0) {
            constexpr int half=fifth::time/2;
            int offset=(f+chain)%half;
            auto sample=field;
            SheetSignal averages{};
            for(int k=0;k<inner;++k) {
                for(int t=0;t<fifth::time;++t) {
                    int position=(t-offset+fifth::time)%fifth::time;
                    Random& stream=position<half ? first : second;
                    for(int s=t*fifth::volume;s<(t+1)*fifth::volume;++s)
                        for(int d=0;d<4;++d) if(d==0 || position%half!=0)
                            lattice.update_edge(sample,4*s+d,fifth::beta,stream);
                }
                auto current=local_shear(sample);
                for(size_t s=0;s<averages.size();++s)
                    for(int i=0;i<3;++i) averages[s][i]+=current[s][i]/inner;
            }
            std::cout.write(reinterpret_cast<const char*>(averages.data()),sizeof(averages));
        }
    }
}
#endif
#endif
