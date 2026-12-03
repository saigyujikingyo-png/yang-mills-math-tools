// Recover both ordinary circles including all time links and inactive Haar links.
#include "ym_four_anchors.hpp"
int main(int argc,char** argv) {
    using namespace fixed_anchor;
    if(argc!=4) throw std::invalid_argument("root id, four-slice output, full output");
    int id=std::stoi(argv[1]);
    if(id<0 || id>=24) throw std::invalid_argument("root id");
    const std::uint64_t seed=982036400380013ULL+909175417ULL*id;
    Random init(seed+318283), anchor(seed+8204737);
    ArmRng a(seed+26001157), b(seed+55001627);
    std::array<ArmRng*,2> arms{&a,&b};
    CirclePair box(side,0,0);
    const SpinMean diagonal(beta), cross(0);
    Field f=box.initialize(init,id%2);
    const int warm=id%4<2?512:896;
    for(int i=0;i<warm;++i) box.sweep(f,anchor,arms,diagonal,cross);
    const Field z=extract(f,side);
    auto write=[](const char* path,const Field& x){
        std::ofstream out(path,std::ios::binary);
        if(!out.write(reinterpret_cast<const char*>(x.data()),x.size()*sizeof(Q)))
            throw std::runtime_error("write failed");
    };
    write(argv[2],z);
    write(argv[3],f);
}
