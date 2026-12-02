// Joint original-field plaquettes and two separated radius-one Wilson refreshes.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "../../../../scalar/mixed_paired_free_arc_boundary.cpp"
#include <fstream>

namespace {
constexpr int length[4]={12,4,4,4}, step[4]={64,1,4,16};
constexpr double beta=2.299188;
using Vec=std::array<double,3>;
using Faces=std::array<std::array<double,6>,768>;
int forward(int site,int d) {
    return site+step[d]*((site/step[d])%length[d]==length[d]-1?1-length[d]:1);
}
double face(const boundary::Field& f,int site,int d,int e) {
    return dot(mul(f[4*site+d],f[4*forward(site,d)+e]),
               mul(f[4*site+e],f[4*forward(site,e)+d]));
}
Vec shear(const boundary::Field& f,int site) {
    Vec v{};
    for(int i=0;i<3;++i) {
        const int j=1+(i+1)%3,k=1+(i+2)%3;
        v[i]=face(f,site,0,i+1)-(face(f,site,j,k)+face(f,forward(site,0),j,k))/2;
    }
    const double iso=(v[0]+v[1]+v[2])/3;
    for(auto& x:v) x-=iso;
    return v;
}
double inner(const Vec& a,const Vec& b) {
    return (a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/3;
}
struct Block {
    int site;
    std::array<std::vector<int>,2> order;
};
Vec refresh(const boundary::Lattice& lattice,const boundary::Field& original,const Block& block,
            int burn,int kept,bool haar,std::uint64_t seed) {
    auto field=original;
    Random rng(seed);
    std::mt19937_64 reflection_rng(seed ^ 0xa49363c71cc5e950ULL);
    const auto& order=block.order[haar ? reflection_rng()%2 : 0];
    if(haar) for(int edge:order) field[edge]=rng.haar();
    Vec mean{};
    for(int sweep=0;sweep<burn+kept;++sweep) {
        for(int edge:order) lattice.update_edge(field,edge,beta,rng);
        if(sweep>=burn) {
            const auto v=shear(field,block.site);
            for(int i=0;i<3;++i) mean[i]+=v[i]/kept;
        }
    }
    return mean;
}
}
int main(int argc,char** argv) {
    if(argc!=12) throw std::invalid_argument("geometry chain frames warm stride skip copies burn kept outer_seed inner_seed");
    std::ifstream geom(argv[1]);
    std::vector<Block> blocks;
    int site;
    while(geom>>site) {
        Block block;
        block.site=site;
        if(site<0||site>=768) throw std::invalid_argument("site");
        for(auto& order:block.order) {
            order.resize(153);
            for(auto& e:order) if(!(geom>>e)||e<0||e>=3072) throw std::invalid_argument("edge");
        }
        blocks.push_back(block);
    }
    if(!geom.eof()||(blocks.size()!=14 && blocks.size()!=65)) throw std::invalid_argument("displacements");
    const int shifts=static_cast<int>(blocks.size())-1;
    const int chain=std::stoi(argv[2]),frames=std::stoi(argv[3]),warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    const int skip=std::stoi(argv[6]),copies=std::stoi(argv[7]),burn=std::stoi(argv[8]),kept=std::stoi(argv[9]);
    if(frames<1||skip<1||copies<2||copies>32||kept<1||burn<0) throw std::invalid_argument("schedule");
    Random outer(std::stoull(argv[10])+1000003ULL*chain);
    const auto inner_seed=std::stoull(argv[11]);
    boundary::Lattice box(4,12,true);
    auto f=box.initialize(outer,chain%2!=0);
    for(int i=0;i<warm;++i) box.sweep(f,beta,outer);
    for(int frame=0;frame<frames;++frame) {
        for(int i=0;i<stride;++i) box.sweep(f,beta,outer);
        Faces vals{};
        for(int s=0;s<768;++s) for(int i=0;i<4;++i) for(int j=i+1;j<4;++j)
            vals[s][i==0?j-1:8-i-j]=face(f,s,i,j);
        std::cout.write(reinterpret_cast<const char*>(vals.data()),sizeof(vals));
        std::array<double,2> out{};
        if(frame%skip==0) {
            const int z=(chain+frame/skip)%shifts;
            std::vector<Vec> a(copies),h(copies);
            for(int i=0;i<copies;++i) for(int side=0;side<2;++side) {
                const auto& block=blocks[side==0?0:z+1];
                const auto seed=inner_seed+100000019ULL*chain+100003ULL*frame+64ULL*i+4ULL*side;
                const auto ao=refresh(box,f,block,burn,kept,false,seed);
                const auto ho=refresh(box,f,block,burn,kept,true,seed+1);
                for(int j=0;j<3;++j) {
                    a[i][j]+=(1-2*side)*ao[j];
                    h[i][j]+=(1-2*side)*ho[j];
                }
            }
            for(int i=0;i<copies;++i) for(int j=0;j<copies;++j) if(i!=j) {
                const double k=double(shifts)/(copies*(copies-1));
                out[0]+=k*(inner(a[i],h[j])-inner(h[i],h[j])/2);
                out[1]+=k*inner(a[i],a[j])/2;
            }
        }
        std::cout.write(reinterpret_cast<const char*>(out.data()),sizeof(out));
    }
}
