// The frozen four-slice reader writes the 69 actual rest-pair columns.
#include "z2-frozen-engine.hpp"
#define main previous_hybrid_entry
#include "../rest-pair/hybrid.cpp"
#undef main
#include "field.hpp"

int main(int argc,char** argv) {
    if(argc!=4)return 2;
    int side=std::stoi(argv[1]),chain=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    if(!paired::admit(side,chain,frames))return 3;
    const auto offset=paired::stream_offset(side,chain);
    Geometry geo(side);
    Lattice box(side,nt,true);
    Random random(paired::outer_seed+offset);
    Field field=box.initialize(random,chain%2);
    for(int j=0;j<320;++j)box.sweep(field,beta,random);
    for(int k=0;k<frames;++k){
        for(int j=0;j<5;++j)box.sweep(field,beta,random);
        hybrid::frame(geo,box,field,chain,k,paired::slab_seed+offset,8);
        auto id=paired::field_id(field);
        std::cout.write(reinterpret_cast<const char*>(id.data()),sizeof(id));
    }
    return std::cout.good()?0:4;
}
