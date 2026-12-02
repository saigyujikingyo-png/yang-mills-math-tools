// All six plaquettes per site on the original periodic 4^3 x 12 outer chain.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"

int main(int argc,char** argv) {
    if (argc!=6) throw std::invalid_argument("chain frames warmup stride seed");
    const int index=std::stoi(argv[1]), frames=std::stoi(argv[2]), warmup=std::stoi(argv[3]), stride=std::stoi(argv[4]);
    if (index<0 || frames<1 || warmup<0 || stride<1) throw std::invalid_argument("invalid schedule");
    constexpr int sites=12*64;
    constexpr double beta=2.299188;
    boundary::Lattice lattice(4,12,true);
    Random rng(std::stoull(argv[5])+1000003ULL*index);
    auto field=lattice.initialize(rng,index%2!=0);
    std::array<std::array<int,4>,sites> next{};
    for (int s=0;s<sites;++s) for(int d=0;d<4;++d) {
        int step=std::array<int,4>{64,1,4,16}[d], length=d==0?12:4;
        next[s][d]=s+step*((s/step)%length==length-1?1-length:1);
    }
    for (int k=0;k<warmup;++k) lattice.sweep(field,beta,rng);
    std::array<std::array<double,6>,sites> faces{};
    for (int frame=0;frame<frames;++frame) {
        for (int k=0;k<stride;++k) lattice.sweep(field,beta,rng);
        for (int s=0;s<sites;++s) for (int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
            int face=i==0?j-1:3+5-i-j;
            faces[s][face]=dot(mul(field[4*s+i],field[4*next[s][i]+j]),
                               mul(field[4*s+j],field[4*next[s][j]+i]));
        }
        std::cout.write(reinterpret_cast<const char*>(faces.data()),sizeof(faces));
    }
}
