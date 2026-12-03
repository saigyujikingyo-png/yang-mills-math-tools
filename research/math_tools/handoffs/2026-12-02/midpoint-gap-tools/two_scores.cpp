// Read four odd raw moments and a second measurable trial on the archived seeds.
#include "seam_observer.hpp"

namespace {
void extra_columns(const boundary::Field& f) {
    Slice electric{}, magnetic{}, response{}, contact{}, source{}, bond{};
    double cost12=0, cost22=0;
    for (int s=0;s<volume*period;++s) {
        const int t=s/volume;
        const Q& u=f[4*s+3];
        Q g{}, force{}, time_difference{};
        for (int j=0;j<3;++j) {
            const int back=move(s,j,-1);
            const Q plus=mul(mul(f[4*s+j],f[4*move(s,j,1)+3]),inverse(f[4*move(s,3,1)+j]));
            const Q minus=mul(mul(inverse(f[4*back+j]),f[4*back+3]),f[4*move(back,3,1)+j]);
            const int sign=j==1 ? 1 : -1;
            if (j>0) {
                magnetic[t]+=sign*dot(u,plus)/volume;
                electric[t]+=sign*dot(mul(f[4*s],f[4*move(s,0,1)+j]),
                    mul(f[4*s+j],f[4*move(s,j,1)]))/volume;
            }
            for (int k=0;k<4;++k) {
                force[k]+=coupling*(plus[k]+minus[k]);
                if (j==0) time_difference[k]=plus[k]-minus[k];
                else g[k]+=sign*(plus[k]+minus[k]);
            }
        }
        const double p=dot(u,g), g2=dot(g,g);
        const double multiplier=(g2-4)/16;
        const double score=3*p-dot(g,force)+p*dot(u,force);
        cost12+=multiplier*score*score/(2*volume*period);
        cost22+=multiplier*multiplier*score*score/(2*volume*period);
        response[t]+=multiplier*coupling*(dot(g,time_difference)-p*dot(u,time_difference))/(2*volume);
        contact[t]+=multiplier*(g2-p*p)/(4*volume);
    }
    for(int t=0;t<period;++t) bond[t]=electric[t]+(magnetic[t]+magnetic[(t+1)%period])/2;
    for(int t=0;t<period;++t) source[t]=bond[t]-bond[(t+1)%period];
    for(int lag : {1,3,5,7}) {
        double value=0;
        for(int t=0;t<period;++t)
            value-=volume*source[(t+period-2)%period]*source[(t+lag)%period]/period;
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
    std::cout<<','<<cost12<<','<<cost22;
}
}

int main(int argc,char** argv) {
    if(argc!=6) throw std::invalid_argument("chain frames warmup stride seed");
    const int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]);
    const int warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    if(chain<0||frames<1||warm<0||stride<1) throw std::invalid_argument("schedule");
    Random rng(std::stoull(argv[5])+1000003ULL*chain);
    boundary::Lattice box(side,period,true);
    auto f=box.initialize(rng,chain%2!=0);
    for(int j=0;j<warm;++j) box.sweep(f,coupling,rng);
    std::cout<<std::setprecision(17);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<stride;++j) box.sweep(f,coupling,rng);
        std::cout<<chain<<','<<i;
        extra_columns(f);
        observe(f);
    }
}
