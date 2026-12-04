// Check old trajectories exactly without pooling any of their observations.
#define PAIRED_PREFIX_LIBRARY
#include "cost.cpp"

int main(int argc,char** argv){
    if(argc!=3)return 2;
    using namespace assay;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]);
    if((l!=4&&l!=6)||id<0||id>1)return 2;
    const auto offset=paired::stream_offset(l,id);
    Geometry g(l);Lattice box(l,nt,true);
    Random outer(482713569100391ULL+offset);
    Field f=box.initialize(outer,id%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,outer);
    for(int frame=0;frame<2;++frame){
        for(int j=0;j<5;++j)box.sweep(f,beta,outer);
        const auto cuts=positions(l,id,frame);
        std::array<double,6> out{};
        for(int t=0;t<nt;++t){
            std::vector<Cut> layers;
            for(int z=0;z<l;++z)layers.push_back({t,z});
            for(auto v:read(g,f,layers).planes)out[0]+=v[0]*v[0]/(nt*l);
        }
        auto raw=read(g,f,cuts),h1=color(g,box,f,cuts);
        for(size_t j=0;j<cuts.size();++j){
            out[1]+=raw.planes[j][0]*raw.planes[j][0]/cuts.size();
            out[2]+=h1.planes[j][0]*h1.planes[j][0]/cuts.size();
        }
        std::array<std::vector<double>,4> tab,sites;
        for(int b=0;b<4;++b){
            Random rng(mix(837579130754687ULL+offset+10000ULL*frame+16+b));
            Field y=f;
            for(int j=0;j<2;++j)sweep(g,box,y,cuts,true,rng);
            for(int j=0;j<2;++j)sweep(g,box,y,cuts,false,rng);
            const auto v=color(g,box,y,cuts);
            for(auto a:v.planes)tab[b].push_back(a[0]);
            for(auto a:v.sites)sites[b].push_back(a[0]);
        }
        auto p=pairs(tab);out[3]=p[0];out[4]=p[1];out[5]=pairs(sites)[0];
        local::emit(out);
    }
}
