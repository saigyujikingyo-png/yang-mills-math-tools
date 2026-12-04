#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

namespace oblique {
struct Observation {
    int side, volume, period;
    std::vector<double> raw, integrated, magnetic, magnetic_four;
    int shift(int s, int axis, int distance) const {
        const int stride[4]={volume,1,side,side*side};
        int step=stride[axis], length=axis==0?period:side;
        int position=(s/step)%length;
        return s+(prefix34::wrap(position+distance,length)-position)*step;
    }
    Observation(int l,int n,const Lattice& box,const Field& field):
        side(l), volume(l*l*l), period(n),raw(n*volume),integrated(raw.size()),
        magnetic(raw.size()),magnetic_four(raw.size()) {
        std::vector<local::Link> tabs(field.size());
        for (int e=0;e<int(field.size());++e) tabs[e]=prefix34::staple(box,field,e);
        for (int s=0;s<int(raw.size());++s) for(int a: {1,2}) for(int b: {0,3}) {
            int sa=shift(s,a,1), sb=shift(s,b,1);
            auto face=local::read(field,tabs,4*s+a,4*sa+b,4*s+b,4*sb+a);
            double sign=a==1?1.:-1.;
            for (int corner: {s,sa,sb,shift(sa,b,1)}) {
                raw[corner]+=sign*face[0]/4;
                integrated[corner]+=sign*face[2]/4;
            }
            if(b==3) {
                magnetic[s]+=sign*face[0];
                magnetic_four[s]+=sign*face[2];
            }
        }
    }
    std::array<double,18> rows() const {
        std::array<double,18> result{};
        for (int s=0;s<int(raw.size());++s) {
            for(int lag=2;lag<=6;++lag) for(int dz=0;dz<=2;++dz) {
                for(int dir: {-1,1}) {
                    int u=shift(shift(s,0,lag),3,dir*dz);
                    double value;
                    if(lag==2) value=raw[s]*raw[u];
                    else if(lag==3) value=(raw[s]*integrated[u]+integrated[s]*raw[u])/2;
                    else value=integrated[s]*integrated[u];
                    result[(lag-2)*3+dz]+=value/(2*raw.size());
                }
            }
            double left=magnetic_four[shift(s,0,-1)],right=magnetic_four[shift(s,0,1)];
            result[15]+=magnetic[s]*magnetic[s]/raw.size();
            result[16]+=magnetic[s]*(left+right)/(2*raw.size());
            result[17]+=left*right/raw.size();
        }
        return result;
    }
};

void fixture() {
    int l=4; Lattice box(l,l,true);Random rng(38469);
    auto original=box.initialize(rng,true), swapped=original;
    auto rotate=[](int s){int x=(s/16)%4, t=s/64;return 64*x+16*t+s%16;};
    for(int i=0;i<256;++i)for(int a=0;a<4;++a) {
        int new_axis=a==0?3:(a==3?0:a);
        swapped[4*rotate(i)+new_axis]=original[4*i+a];
    }
    Observation a(l,l,box,original),b(l,l,box,swapped);
    for(int i=0;i<256;++i) {
        if(std::abs(a.raw[i]-b.raw[rotate(i)])>5e-14 ||
           std::abs(a.integrated[i]-b.integrated[rotate(i)])>5e-14)
            throw std::logic_error("coordinate swap failed");
    }
}
}

int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--check"){oblique::fixture();return 0;}
    if(argc!=7)return 2;
    int side=std::stoi(argv[1]), chain=std::stoi(argv[2]), nf=std::stoi(argv[3]);
    int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    Random rng(std::stoull(argv[6])+1000000007ULL*side+1000003ULL*chain);
    Lattice box(side,nt,true);auto field=box.initialize(rng,chain%2);
    for(int i=0;i<warm;++i)box.sweep(field,beta,rng);
    for(int f=0;f<nf;++f){
        for(int i=0;i<stride;++i)box.sweep(field,beta,rng);
        local::emit(oblique::Observation(side,nt,box,field).rows());
    }
    return std::cout.good()?0:4;
}
