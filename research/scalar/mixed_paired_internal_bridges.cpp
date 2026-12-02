// All spatial magnetic slices on an ordinary periodic Wilson circle.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"

int main(int argc,char** argv){
    if(argc!=3)throw std::invalid_argument("m and chain required");
    const int m=std::stoi(argv[1]), chain=std::stoi(argv[2]);
    if((m!=6 && m!=12) || chain<0 || chain>=12)throw std::invalid_argument("unsupported geometry or chain");
    boundary::Lattice box(2*m,m,true);
    const double beta=m==6?2.299188:2.510363;
    Random rng(7834295193751ULL+3503671ULL*m+587239ULL*chain);
    auto field=box.initialize(rng,chain%2);
    const int warm=m==6?(chain%4<2?384:768):(chain%4<2?512:896);
    const int records=m==6?192:96;
    std::cout<<std::setprecision(16)<<"chain,phase,sweep";
    for(int t=0;t<m;++t)std::cout<<",M"<<t;
    std::cout<<'\n';
    auto record=[&](int phase,int sweep){
        std::cout<<chain<<','<<phase<<','<<sweep;
        for(double value:box.magnetic(field))std::cout<<','<<value;
        std::cout<<'\n';
    };
    for(int i=1;i<=warm;++i){box.sweep(field,beta,rng);if(i%64==0)record(0,i);}
    for(int i=1;i<=4*records;++i){box.sweep(field,beta,rng);if(i%4==0)record(1,i);}
}
