// Fifth-lag shear correlations in the same finite box as the two loop witnesses.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <iomanip>

namespace fifth {
#ifndef IR_FIFTH_PERIOD
#define IR_FIFTH_PERIOD 12
#endif
#ifndef IR_FIFTH_SPATIAL_LENGTH
#define IR_FIFTH_SPATIAL_LENGTH 4
#endif
constexpr int length=IR_FIFTH_SPATIAL_LENGTH, time=IR_FIFTH_PERIOD, half=time/2, volume=length*length*length;
static_assert(length>=4);
static_assert(time>=12 && time%2==0);
constexpr double beta=2.299188;
using Signal=std::array<std::array<double,3>,time>;

int next(int site,int axis) {
    const int stride=axis==0 ? volume : axis==1 ? 1 : axis==2 ? length : length*length;
    const int extent=axis==0 ? time : length;
    return site+stride*((site/stride)%extent==extent-1 ? 1-extent : 1);
}

Signal shear(const boundary::Field& field) {
    Signal electric{},magnetic{},result{};
    for(int s=0;s<volume*time;++s) {
        for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
            const double p=dot(mul(field[4*s+i],field[4*next(s,i)+j]),
                               mul(field[4*s+j],field[4*next(s,j)+i]));
            if(i==0) electric[s/volume][j-1]+=p/volume;
            else magnetic[s/volume][5-i-j]+=p/volume;
        }
    }
    for(int t=0;t<time;++t) {
        auto& row=result[t];
        for(int i=0;i<3;++i) row[i]=electric[t][i]-(magnetic[t][i]+magnetic[(t+1)%time][i])/2;
        const double mean=(row[0]+row[1]+row[2])/3;
        for(double& x:row) x-=mean;
    }
    return result;
}

double correlation(const Signal& a,int lag,const std::vector<int>& origins) {
    double sum=0;
    for(int t:origins) for(int i=0;i<3;++i) sum+=a[t][i]*a[(t+lag)%time][i];
    return volume*sum/(3*origins.size());
}

std::vector<int> middle_pairs(int lag,int offset,int width=1) {
    std::vector<int> best;
    int used=-1;
    for(int t=0;t<time;++t) {
        int a=(t-offset+time)%time,b=(a+lag)%time;
        if(a/half==b/half || a%half+width>half || b%half+width>half) continue;
        int depth=std::min({a%half,half-width-a%half,b%half,half-width-b%half});
        if(depth>used) { best.clear(); used=depth; }
        if(depth==used) best.push_back(t);
    }
    if(best.empty()) throw std::logic_error("no separated pair of insertion supports");
    return best;
}

double ward(const Signal& source,int v,const std::vector<int>& origins) {
    double sum=0;
    for(int t:origins) {
        int u=(t+v+2)%time;
        for(int i=0;i<3;++i)
            sum+=(source[t][i]-source[(t+1)%time][i])*(source[(u+1)%time][i]-source[u][i]);
    }
    return volume*sum/(3*origins.size());
}

void run(int chain,int frames,int warm,int inner,int stride,unsigned long long pilot_seed,bool dyadic) {
    boundary::Lattice box(length,time,true);
    Random outer(pilot_seed+1000003ULL*chain);
    Random first(pilot_seed+97837ULL+1900283ULL*chain);
    Random second(pilot_seed+91827364573ULL+2129929ULL*chain);
    auto field=box.initialize(outer,chain%2!=0);
    for(int k=0;k<warm;++k) box.sweep(field,beta,outer);
    std::vector<int> all;
    for(int t=0;t<time;++t) all.push_back(t);
    std::cout<<std::setprecision(16);
    for(int f=0;f<frames;++f) {
        for(int k=0;k<stride;++k) box.sweep(field,beta,outer);
        auto raw=shear(field);
        std::cout<<chain<<','<<f;
        for(int k=1;k<=6;++k) std::cout<<','<<correlation(raw,k,all);
        if(inner>0) {
            int offset=(f+chain)%half;
            auto sample=field;
            Signal averages{};
            for(int k=0;k<inner;++k) {
                for(int t=0;t<time;++t) {
                    int position=(t-offset+time)%time;
                    Random& rng=position<half ? first : second;
                    for(int s=t*volume;s<(t+1)*volume;++s)
                        for(int d=0;d<4;++d) if(d==0 || position%half!=0)
                            box.update_edge(sample,4*s+d,beta,rng);
                }
                auto value=shear(sample);
                for(int t=0;t<time;++t) for(int i=0;i<3;++i) averages[t][i]+=value[t][i]/inner;
            }
            for(int k=1;k<=6;++k) std::cout<<','<<correlation(averages,k,middle_pairs(k,offset));
            if(dyadic) {
                for(int v:{1,2,3,5,9}) std::cout<<','<<ward(raw,v,all);
                for(int v:{1,2,3,5,9}) std::cout<<','<<ward(averages,v,middle_pairs(v+2,offset,2));
            }
        }
        std::cout<<'\n';
    }
}
}

int main(int argc,char** argv) {
    if(argc!=7 && argc!=8) throw std::invalid_argument("chain frames warmup inner_sweeps outer_stride seed [dyadic]");
    int chain=std::stoi(argv[1]), frames=std::stoi(argv[2]), warm=std::stoi(argv[3]);
    int inner=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    if(chain<0 || frames<1 || warm<0 || inner<0 || stride<1)
        throw std::invalid_argument("invalid sampling range");
    bool dyadic=argc==8;
    if(dyadic && (std::string(argv[7])!="dyadic" || fifth::time<24 || inner==0))
        throw std::invalid_argument("dyadic readout requires a 24-slice or longer circle and split slabs");
    fifth::run(chain,frames,warm,inner,stride,std::stoull(argv[6]),dyadic);
}
