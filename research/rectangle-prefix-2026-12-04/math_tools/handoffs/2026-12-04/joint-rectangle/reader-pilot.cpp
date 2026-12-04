#define RECT_OBSERVER_LIBRARY
#include "observer.cpp"

int main(int argc,char** argv) {
    if(argc!=4)return 2;
    const int side=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    if((side!=4 && side!=6) || chain<0 || chain>=8)return 2;
    Geometry g(side);
    Lattice box(side,nt,true);
    Random rng(std::stoull(argv[3])+1000000007ULL*side+1000003ULL*chain);
    Field f=box.initialize(rng,chain%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,rng);
    for(int frame=0;frame<12;++frame) {
        for(int i=0;i<5;++i)box.sweep(f,beta,rng);
        const auto obs=rect::observe(g,box,f);
        std::cout.write(reinterpret_cast<const char*>(&obs),sizeof(obs));
    }
    return std::cout.good()?0:4;
}
