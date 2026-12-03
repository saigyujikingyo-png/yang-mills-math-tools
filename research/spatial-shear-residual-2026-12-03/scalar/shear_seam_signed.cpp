// One periodic Wilson field supplies all time translates and both reflected legs.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <iomanip>

namespace {
constexpr int side = 4, volume = 64, period = 224;
constexpr double coupling = 2.299188;
using Slice = std::array<double, period>;

int move(int site, int axis, int sign) {
    constexpr int stride[] = {volume, 1, side, side*side};
    const int extent = axis == 0 ? period : side;
    int x = site/stride[axis] % extent;
    return site + stride[axis]*((x+sign+extent)%extent-x);
}

void observe(const boundary::Field& field) {
    Slice electric{}, magnetic{}, response{}, cost{}, contact{}, bond{}, source{};
    for (int s=0; s<period*volume; ++s) {
        int t=s/volume;
        const Q& z=field[4*s+3];
        Q signed_time{}, g{}, force{};
        for (int j=0; j<3; ++j) {
            int b=move(s,j,-1);
            Q plus=mul(mul(field[4*s+j],field[4*move(s,j,1)+3]),inverse(field[4*move(s,3,1)+j]));
            Q minus=mul(mul(inverse(field[4*b+j]),field[4*b+3]),field[4*move(b,3,1)+j]);
            int sign=j==1 ? 1 : -1;
            if (j>0) {
                magnetic[t]+=sign*dot(z,plus)/volume;
                electric[t]+=sign*dot(mul(field[4*s],field[4*move(s,0,1)+j]),
                                      mul(field[4*s+j],field[4*move(s,j,1)]))/volume;
            }
            for (int i=0; i<4; ++i) {
                force[i]+=coupling*(plus[i]+minus[i]);
                if (j==0) signed_time[i]=plus[i]-minus[i];
                else g[i]+=sign*(plus[i]+minus[i]);
            }
        }
        const double p=dot(z,g);
        const double score=3*p-dot(g,force)+p*dot(z,force);
        // Average of the two legal color trials, each normalized per volume.
        cost[t]+=score*score/(2*volume);
        response[t]+=coupling*(dot(g,signed_time)-p*dot(z,signed_time))/(2*volume);
        contact[t]+=(dot(g,g)-p*p)/(4*volume);
    }
    for(int t=0;t<period;++t) bond[t]=electric[t]+(magnetic[t]+magnetic[(t+1)%period])/2;
    for(int t=0;t<period;++t) source[t]=bond[t]-bond[(t+1)%period];
    for(int lag : {0,2,4,6,8,10}) {
        double value=0;
        for(int t=0;t<period;++t) value-=volume*source[(t+period-2)%period]*source[(t+lag)%period]/period;
        std::cout<<','<<value;
    }
    for(int j=0;j<=7;++j) {
        double value=0;
        for(int t=0;t<period;++t) {
            value+=volume*response[t]*(source[(t+j)%period]+source[(t+period-j-2)%period])/(2*period);
            if(j==0) value+=contact[t]/period;
        }
        std::cout<<','<<value;
    }
    double common_cost=0;
    for(double value : cost) common_cost+=value/period;
    std::cout<<','<<common_cost<<'\n';
}
}

int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--fixture") {
        Random rng(99315251);
        boundary::Lattice box(side,period,true);
        auto field=box.initialize(rng,true);
        box.sweep(field,coupling,rng);
        std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(Q));
        std::cout<<std::setprecision(17)<<"0,0";
        observe(field);
        return 0;
    }
    if(argc!=6) throw std::invalid_argument("chain frames warmup stride seed");
    int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    if(chain<0 || frames<1 || warm<0 || stride<1) throw std::invalid_argument("invalid design");
    Random rng(std::stoull(argv[5])+1000003ULL*chain);
    boundary::Lattice box(side,period,true);
    auto field=box.initialize(rng,chain%2!=0);
    for(int s=0;s<warm;++s) box.sweep(field,coupling,rng);
    std::cout<<std::setprecision(17);
    for(int f=0;f<frames;++f) {
        for(int s=0;s<stride;++s) box.sweep(field,coupling,rng);
        std::cout<<chain<<','<<f;
        observe(field);
    }
}
