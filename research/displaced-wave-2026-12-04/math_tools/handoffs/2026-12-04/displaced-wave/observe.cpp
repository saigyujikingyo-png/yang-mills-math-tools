#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

int main(int argc,char** argv) {
    using namespace prefix34;
    if(argc==2 && std::string(argv[1])=="--check") { test_geometry(); return 0; }
    if(argc!=7) return 2;
    const int l=std::stoi(argv[1]), chain=std::stoi(argv[2]), frames=std::stoi(argv[3]);
    const int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    Random rng(std::stoull(argv[6])+1000000007ULL*l+1000003ULL*chain);
    Geometry geo(l);
    Lattice box(l,nt,true);
    Field f=box.initialize(rng,chain%2);
    for(int i=0;i<warm;++i) box.sweep(f,beta,rng);
    for(int frame=0;frame<frames;++frame) {
        for(int i=0;i<stride;++i) box.sweep(f,beta,rng);
        LocalReads d(geo,box,f);
        std::array<double,12> row{};
        for(int t=0;t<nt;++t) for(int p=0;p<geo.v;++p) {
            const auto idx=[&](int dt,int z) {
                int site=wrap(p+(z*l*l),geo.v);
                return wrap(t+dt,nt)*geo.v+site;
            };
            const double a=d.four[idx(0,0)],raw=d.raw[idx(0,0)];
            for(int r=0;r<=2;++r) for(int dt=2;dt<=4;++dt) {
                double sym=(d.four[idx(dt,r)]+d.four[idx(-dt,r)]
                           +d.four[idx(dt,-r)]+d.four[idx(-dt,-r)])/4;
                row[3*r+dt-2]+=a*sym;
            }
            row[9]+=raw*raw;
            row[10]+=raw*(d.four[idx(-1,0)]+d.four[idx(1,0)])/2;
            row[11]+=d.four[idx(-1,0)]*d.four[idx(1,0)];
        }
        for(auto &v:row) v/=nt*geo.v;
        local::emit(row);
    }
    return std::cout.good()?0:4;
}
