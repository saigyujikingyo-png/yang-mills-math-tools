// Cross-correlations of two genuine spatial slices and the eight half-period translations.
#define ENDPOINT_MEASURE_NO_MAIN
#include "mixed_paired_endpoint_measure.cpp"

int main(int argc,char** argv) {
    if(argc!=8) return 2;
    int m=std::stoi(argv[1]), chain=std::stoi(argv[2]), warm=std::stoi(argv[3]);
    int count=std::stoi(argv[4]), stride=std::stoi(argv[5]), target=std::stoi(argv[7]);
    double beta=std::stod(argv[6]);
    int l=2*m, v=l*l*l, H=m/2;
    endpoint_measure::Geometry geometry(m,m);
    uint64_t seed=7151421295831ULL+283781091ULL*target+3182753ULL*m+29741ULL*chain;
    Random rng(seed), origins(seed+138724123911ULL);
    Slab box(l,m,0,rng,chain%2,true);
    std::vector<std::array<int,8>> shifts(v);
    for(int x=0;x<v;++x) for(int z=0;z<8;++z) {
        int y=0;
        for(int i=0,d=1;i<3;++i,d*=l)
            y+=d*(((x/d)%l+((z>>i)&1)*m)%l);
        shifts[x][z]=y;
    }
    for(int x=0;x<v;++x) for(int i=0;i<8;++i) for(int j=0;j<8;++j)
        if(shifts[shifts[x][i]][j]!=shifts[x][i^j]) throw std::runtime_error("translation group");
    for(int k=0;k<warm;++k) box.sweep(beta,rng);
    std::cout<<std::setprecision(14)<<"# draw origin M_raw M_smooth QA QB W1 W2 W3 cross_0 ... cross_7\n";
    for(int k=0;k<count;++k) {
        for(int j=0;j<stride;++j) box.sweep(beta,rng);
        auto u=box.snapshot();
        int t=int(origins.uniform()*H);
        auto a=geometry.endpoint(u,t), b=geometry.endpoint(u,t+H);
        std::array<double,8> cross{};
        double qa=0,qb=0;
        for(int x=0;x<v;++x) {
            qa+=a.local[x]*a.local[x];qb+=b.local[x]*b.local[x];
            for(int z=0;z<8;++z) cross[z]+=a.local[x]*b.local[shifts[x][z]];
        }
        std::cout<<k<<" "<<t<<" "<<(a.raw+b.raw)/2<<" "<<(a.smooth+b.smooth)/2<<" "<<qa/v<<" "<<qb/v;
        for(int i=0;i<3;++i) std::cout<<" "<<a.winding[i]*b.winding[i];
        for(double e:cross) std::cout<<" "<<e/v;
        std::cout<<"\n";
    }
}
