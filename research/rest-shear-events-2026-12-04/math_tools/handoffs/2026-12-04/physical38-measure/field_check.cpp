// Independent signed check at the archived six-cube parent. Pairing the upper
// plane with its translated copy recovers the previous two-plane average.
#include "six-lib.hpp"

int main() {
    using namespace magnetic37;
    Geometry g(l);Lattice full(l,nt,true);Random rng(paired::outer_seed+paired::stream_offset(l,0));
    auto f=full.initialize(rng,false);for(int i=0;i<325;++i)full.sweep(f,beta,rng);
    std::array<std::array<Word,3>,nt> volume{};
    std::array<double,19> sum{};
    for(int t=0;t<nt;++t)for(int axis=0;axis<3;++axis) {
        std::array<Word,l> bare{};std::array<double,l> p6{};
        for(int z=0;z<l;++z) {
            const auto v=three_words(g,full,f,t,Plane(z,axis));
            bare[z]=whole(v.raw);p6[z]=whole(v.integral)[0];
        }
        const double w=1./(nt*l*3);
        for(int z=0;z<l;++z) {
            const double p=bare[z][0],b=bare[z][1],m=bare[z][2];
            const Word v={m,b,(p+bare[(z+l-1)%l][0])/2};
            int k=0;for(int i=0;i<3;++i)for(int j=i;j<3;++j)sum[k++]+=w*v[i]*v[j];
            sum[6]+=w*p*p;sum[7]+=w*p*bare[(z+l/2)%l][0];
            sum[17]+=w*p6[z]*p6[(z+l/2)%l];sum[18]+=w*p6[z]*p6[z];
            for(int i=0;i<3;++i)volume[t][axis][i]+=v[i]/std::sqrt(l);
        }
    }
    for(int lag=0;lag<=2;++lag)for(int t=0;t<nt;++t)for(int axis=0;axis<3;++axis)
        for(int j=0;j<3;++j)sum[8+3*lag+j]+=volume[t][axis][j]
            *(volume[(t+lag)%nt][axis][0]+volume[(nt+t-lag)%nt][axis][0])/(6*nt);
    const auto digest=paired::field_id(f);
    std::cout<<std::setprecision(17)<<digest[0]<<' '<<digest[1];
    for(double x:sum)std::cout<<' '<<x;
    std::cout<<'\n';return std::cout.good()?0:2;
}
