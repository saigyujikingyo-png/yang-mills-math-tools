#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

namespace spatial40 {
struct SliceShear {
    int side, volume;
    std::vector<double> raw, integrated;
    SliceShear(int l, const Lattice& box, const Field& field)
        : side(l), volume(l*l*l), raw(volume*nt), integrated(raw.size()) {
        std::vector<local::Link> staple(field.size());
        for (int e=0;e<int(field.size());++e) staple[e]=prefix34::staple(box,field,e);
        for (int s=0;s<int(raw.size());++s) {
            for (int axis:{1,2}) {
                const int stride=axis==1?1:side;
                const int next=s+(((s/stride)%side+1)%side-(s/stride)%side)*stride;
                const int upper=shift_z(s,1);
                const auto p=local::read(field,staple,4*s+axis,4*next+3,4*s+3,4*upper+axis);
                const int sign=axis==1?1:-1;
                raw[s]+=sign*p[0];
                integrated[s]+=sign*p[2];
            }
        }
    }
    int shift_z(int s,int dz) const {
        const int z=(s/(side*side))%side;
        return s+(((z+dz+side)%side)-z)*side*side;
    }
    std::vector<double> rows() const {
        const int offsets=side/2+1;
        std::vector<double> out(5*offsets);
        for (int i=0;i<int(raw.size());++i) for (int k=0;k<=4;++k) {
            int other=(i+volume*k)%raw.size();
            for (int z=0;z<offsets;++z) for (int sign:{-1,1}) {
                const int j=shift_z(other,sign*z);
                const double value=k==0 ? raw[i]*raw[j] :
                    k==1 ? (integrated[i]*raw[j]+raw[i]*integrated[j])/2 :
                           integrated[i]*integrated[j];
                out[offsets*k+z]+=value;
            }
        }
        for (double& x:out) x/=2*raw.size();
        return out;
    }
};
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--check") {
        Lattice box(4,nt,true); Random rng(508741); Field f=box.initialize(rng,false);
        auto shear=spatial40::SliceShear(4,box,f);
        auto rows=shear.rows();
        for(double x:rows) if(x!=0) return 3;
        return 0;
    }
    if(argc!=7) return 2;
    int side=std::stoi(argv[1]), chain=std::stoi(argv[2]), frames=std::stoi(argv[3]);
    int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    if ((side!=4&&side!=6)||chain<0||frames<1||warm<0||stride<1) return 2;
    Random rng(std::stoull(argv[6])+1000000007ULL*side+1000003ULL*chain);
    Lattice box(side,nt,true);
    auto field=box.initialize(rng,chain%2);
    for(int i=0;i<warm;++i)box.sweep(field,beta,rng);
    for(int t=0;t<frames;++t){
        for(int i=0;i<stride;++i)box.sweep(field,beta,rng);
        auto rows=spatial40::SliceShear(side,box,field).rows();
        std::cout.write(reinterpret_cast<const char*>(rows.data()),rows.size()*sizeof(double));
    }
    return std::cout.good()?0:4;
}
