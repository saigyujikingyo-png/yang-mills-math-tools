// Read exactly the archived cyclic-transfer outer path, with no inner updates.
#define RECT_OBSERVER_LIBRARY
#include "observer.cpp"

int main(int argc,char** argv) {
    if(argc!=3)return 2;
    const int id=std::stoi(argv[1]),frames=std::stoi(argv[2]);
    if(id<0 || id>=72 || frames<1 || frames>64)return 2;
    constexpr int period=224;
    constexpr int side=4;
    Geometry g(side);
    Lattice box(side,period,true);
    Random rng(839220314701351ULL+1000003ULL*id);
    Field f=box.initialize(rng,id%2!=0);
    for(int i=0;i<480;++i)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<6;++j)box.sweep(f,beta,rng);
        const auto out=rect::observe<period>(g,box,f);
        std::cout.write(reinterpret_cast<const char*>(&out),sizeof(out));
    }
    return std::cout.good()?0:4;
}
