// Independent ordinary six-step circle and six-slice free arc in the D geometry.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <fstream>

int main(int argc,char** argv){
    if(argc!=3&&argc!=4)throw std::invalid_argument("root number, output path, optional thickness required");
    const int r=std::stoi(argv[1]),l=12,m=6,v=l*l*l;
    const int h=argc==4?std::stoi(argv[3]):3,offset=(m-1-h)/2;
    if(h!=3&&h!=5)throw std::invalid_argument("thickness 3 or 5");
    if(r<0||r>=12)throw std::invalid_argument("root 0..11");
    const double beta=2.299188;
    boundary::Lattice circle(l,m,true),arc(l,m,false);
    Random rc(4711003371017ULL+832913ULL*r+199171ULL);
    Random ra(4711003371017ULL+17893174619ULL+932101ULL*r);
    auto c=circle.initialize(rc,r%2), b=arc.initialize(ra,(r/2)%2);
    int warm=r<6?512:896;
    for(int k=0;k<warm;++k){circle.sweep(c,beta,rc);arc.sweep(b,beta,ra);}
    const auto cm=circle.magnetic(c),bm=arc.magnetic(b);
    std::array<int,4> slices{m-h,offset,0,offset+h};
    std::ofstream out(argv[2],std::ios::binary);
    if(!out)throw std::runtime_error("cannot write root");
    for(int a=0;a<4;++a){
        const auto& source=a%2?b:c;
        for(int x=0;x<v;++x)for(int i=1;i<=3;++i){
            const Q& edge=source[4*(slices[a]*v+x)+i];
            out.write(reinterpret_cast<const char*>(edge.data()),4*sizeof(double));
        }
    }
    out.close();if(!out)throw std::runtime_error("incomplete root");
    std::cout<<std::setprecision(17)<<r<<','<<warm<<','<<cm[slices[0]]<<','<<bm[slices[1]]<<','<<cm[0]<<','<<bm[slices[3]]<<'\n';
}
