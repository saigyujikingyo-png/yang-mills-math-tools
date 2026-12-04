#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"
#include "previous-clover.hpp"

// Split the same clover into the two temporal and two longitudinal half clovers.
// Pair classification uses lower bounds on the distance of all their vertices.
namespace derivative41 {
using Groups=std::array<double,4>;
using Pair=std::array<int,2>;
const std::array<Pair,4> dt={Pair{-1,0},Pair{0,1},Pair{0,0},Pair{0,0}};
const std::array<Pair,4> dz={Pair{0,0},Pair{0,0},Pair{-1,0},Pair{0,1}};

int gap(Pair a, Pair b, int delta, int length) {
    int best=length;
    for(int x=a[0];x<=a[1];++x)for(int y=b[0];y<=b[1];++y) {
        int v=prefix34::wrap(y+delta-x,length);
        best=std::min(best,std::min(v,length-v));
    }
    return best;
}
struct Geometry41 {
    int side,nt,vol;
    Geometry41(int l,int n):side(l),nt(n),vol(l*l*l){}
    int shift(int s,int axis,int d)const{
        const int stride[]={vol,1,side,side*side};
        int step=stride[axis],length=axis==0?nt:side,pos=(s/step)%length;
        return s+(prefix34::wrap(pos+d,length)-pos)*step;
    }
};
struct Reader {
    Geometry41 geom;
    std::vector<Groups> raw,mean;
    Reader(int l,int n,const Lattice& box,const Field& f):geom(l,n),raw(geom.vol*n),mean(raw.size()){
        std::vector<local::Link> tabs(f.size());
        for(int e=0;e<int(f.size());++e)tabs[e]=prefix34::staple(box,f,e);
        for(int s=0;s<int(raw.size());++s) for(int a:{1,2}) for(int b:{0,3}) {
            int sa=geom.shift(s,a,1),sb=geom.shift(s,b,1),sab=geom.shift(sa,b,1);
            auto v=local::read(f,tabs,4*s+a,4*sa+b,4*s+b,4*sb+a);
            double w=(a==1?.25:-.25);
            int g0=(b==0?1:3); // the face runs forward in t or z from its lower corner
            for(int i:{s,sa}){raw[i][g0]+=w*v[0];mean[i][g0]+=w*v[2];}
            for(int i:{sb,sab}){raw[i][g0-1]+=w*v[0];mean[i][g0-1]+=w*v[2];}
        }
    }
    std::array<double,30> measure()const{
        std::array<double,30> out{};
        for(int t=2;t<=6;++t)for(int z=0;z<3;++z)for(int sign:{-1,1}){
            int mode[4][4];
            for(int a=0;a<4;++a)for(int b=0;b<4;++b)
                mode[a][b]=std::max(gap(dt[a],dt[b],t,geom.nt),gap(dz[a],dz[b],sign*z,geom.side));
            int col=3*(t-2)+z;
            for(int i=0;i<int(raw.size());++i){
                int j=geom.shift(geom.shift(i,0,t),3,sign*z);
                for(int a=0;a<4;++a)for(int b=0;b<4;++b){
                    double r=raw[i][a]*raw[j][b],m=mean[i][a]*mean[j][b];
                    double one=(raw[i][a]*mean[j][b]+mean[i][a]*raw[j][b])/2;
                    out[col]+=(mode[a][b]>=2?m:(mode[a][b]==1?one:r));
                    out[col+15]+=(t>=4?m:(t==3?one:r));
                }
            }
        }
        for(double& value:out)value/=2*raw.size();
        return out;
    }
};
void check(){
    int l=4,n=16;Lattice box(l,n,true);Random rng(38418);
    auto f=box.initialize(rng,true);Reader split(l,n,box,f);
    oblique::Observation old(l,n,box,f);
    for(int i=0;i<int(old.raw.size());++i){
        double v=0,m=0;for(int j=0;j<4;++j){v+=split.raw[i][j];m+=split.mean[i][j];}
        if(std::abs(v-old.raw[i])>1.e-13||std::abs(m-old.integrated[i])>1.e-13)
            throw std::logic_error("clover groups disagree");
    }
    auto before=old.rows();auto both=split.measure();
    for(int i=0;i<15;++i)if(std::abs(before[i]-both[i+15])>2.e-13)
        throw std::logic_error("previous fifteen observables disagree");
    for(int i=6;i<15;++i)if(std::abs(both[i]-both[i+15])>2.e-13)
        throw std::logic_error("distant integrations disagree");
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--check"){derivative41::check();return 0;}
    if(argc!=8)return 2;
    int l=std::stoi(argv[1]),n=std::stoi(argv[2]),chain=std::stoi(argv[3]),frames=std::stoi(argv[4]);
    int warm=std::stoi(argv[5]),stride=std::stoi(argv[6]);
    if(l<4||n<16||l%2||n%2||chain<0||frames<1||warm<0||stride<1)return 2;
    Random rng(std::stoull(argv[7])+1000000007ULL*l+1000003ULL*chain);
    Lattice box(l,n,true);auto f=box.initialize(rng,chain%2);
    for(int j=0;j<warm;++j)box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j){
        for(int it=0;it<stride;++it)box.sweep(f,beta,rng);
        local::emit(derivative41::Reader(l,n,box,f).measure());
    }
    return std::cout.good()?0:4;
}
