// Finite conditional Wilson updates for upper and lower block-norm estimators.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <fstream>

namespace {
constexpr double beta=2.299188;
using Vec=std::array<double,3>;
const int lengths[4]={12,4,4,4}, strides[4]={64,1,4,16};
int forward(int s,int d) {
    return s+strides[d]*((s/strides[d])%lengths[d]==lengths[d]-1?1-lengths[d]:1);
}
double face(const boundary::Field& f,int s,int d,int e) {
    return dot(mul(f[4*s+d],f[4*forward(s,d)+e]),mul(f[4*s+e],f[4*forward(s,e)+d]));
}
Vec shear(const boundary::Field& f,int site) {
    Vec out{};
    for(int i=0;i<3;++i) {
        int j=1+(i+1)%3,k=1+(i+2)%3;
        out[i]=face(f,site,0,i+1)-(face(f,site,j,k)+face(f,forward(site,0),j,k))/2;
    }
    double iso=(out[0]+out[1]+out[2])/3;
    for(double& v:out) v-=iso;
    return out;
}
double product(const Vec& a,const Vec& b) {
    return (a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/3;
}
double calibration(const boundary::Field& f) {
    std::array<Vec,12> average{};
    for(int s=0;s<768;++s) {
        auto v=shear(f,s);
        for(int i=0;i<3;++i) average[s/64][i]+=v[i]/64;
    }
    double result=0;
    for(int t=0;t<12;++t) result+=64*product(average[t],average[(t+1)%12])/12;
    return result;
}
Vec sample(const boundary::Lattice& box,const boundary::Field& original,
           const std::vector<int>& edges,int burn,int kept,bool restart,std::uint64_t seed) {
    auto f=original;
    Random rng(seed);
    if(restart) for(int edge:edges) f[edge]=rng.haar();
    Vec out{};
    for(int step=0;step<burn+kept;++step) {
        for(int edge:edges) box.update_edge(f,edge,beta,rng);
        if(step>=burn) {
            const auto v=shear(f,0);
            for(int i=0;i<3;++i) out[i]+=v[i]/kept;
        }
    }
    return out;
}
}
int main(int argc,char** argv) {
    if(argc!=12) throw std::invalid_argument("geometry chain frames warm stride outer_seed skip copies burn kept inner_seed");
    std::ifstream input(argv[1]);
    std::array<std::vector<int>,3> blocks;
    for(auto& edges:blocks) {
        int size,edge;
        if(!(input>>size)||size<=0) throw std::invalid_argument("invalid block");
        for(int i=0;i<size;++i) {
            if(!(input>>edge)||edge<0||edge>=3072) throw std::invalid_argument("invalid link");
            edges.push_back(edge);
        }
    }
    const int chain=std::stoi(argv[2]),frames=std::stoi(argv[3]),warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    const int skip=std::stoi(argv[7]),copies=std::stoi(argv[8]),burn=std::stoi(argv[9]),kept=std::stoi(argv[10]);
    if(frames<1||skip<1||copies<2||copies>50||burn<0||kept<1) throw std::invalid_argument("invalid schedule");
    Random outer(std::stoull(argv[6])+1000003ULL*chain);
    const auto inner=std::stoull(argv[11]);
    boundary::Lattice box(4,12,true);
    auto f=box.initialize(outer,chain%2!=0);
    for(int s=0;s<warm;++s) box.sweep(f,beta,outer);
    for(int frame=0;frame<frames;++frame) {
        for(int s=0;s<stride;++s) box.sweep(f,beta,outer);
        std::array<double,7> row{};
        row[0]=calibration(f);
        if(frame%skip==0) for(int r=0;r<3;++r) {
            std::vector<Vec> a(copies),h(copies);
            for(int k=0;k<copies;++k) {
                auto seed=inner+100000019ULL*chain+100003ULL*frame+1000ULL*r+2*k;
                a[k]=sample(box,f,blocks[r],burn,kept,false,seed);
                h[k]=sample(box,f,blocks[r],burn,kept,true,seed+1);
            }
            for(int i=0;i<copies;++i) for(int j=0;j<copies;++j) if(i!=j) {
                row[1+2*r]+=(2*product(a[i],h[j])-product(h[i],h[j]))/(copies*(copies-1));
                row[2+2*r]+=product(a[i],a[j])/(copies*(copies-1));
            }
        }
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
}
