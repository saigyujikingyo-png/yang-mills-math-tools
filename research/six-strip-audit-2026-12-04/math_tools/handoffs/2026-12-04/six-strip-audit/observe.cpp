// Extends the pinned four-edge Wilson integrator with the actual six-cube walls.
#include "six_denominator.inc"

namespace six_strip {
using namespace denominator;
struct Plane {
    std::array<double,L> h{}, q{};
};
using Slice = std::array<Plane,3>;
double loop(const Field& f,int t,int x,int axis) {
    Q value=identity;
    for(int i=0;i<L;++i,x=next(x,axis)) value=mul(value,f[edge(t,x,axis)]);
    return value[0];
}
Plane plane(const Field& f,int t,int n) {
    std::array<int,3> stride{1,L,L*L};
    int a=(n+1)%3,b=(n+2)%3;
    Plane p;
    for(int d:{a,b}) {
        int tangent=d==a?b:a;
        double sign=d==a?1.:-1.;
        std::array<std::array<double,L>,L> winding{};
        for(int z=0;z<L;++z) for(int j=0;j<L;++j)
            winding[z][j]=loop(f,t,stride[n]*z+stride[tangent]*j,d);
        for(int z=0;z<L;++z) for(int j=0;j<L;++j) {
            p.h[z]+=sign*winding[z][j]*winding[z][(j+1)%L];
            p.q[z]+=sign*winding[z][j]*winding[(z+1)%L][j];
        }
    }
    return p;
}
void geometry() {
    fixture();
    Lattice box(L,N,true);
    Random rng(884857);
    Field f=box.initialize(rng,true);
    for(int t:{0,39}) for(int n=0;n<3;++n) {
        int stride[3]={1,L,L*L};
        int a=(n+1)%3, b=(n+2)%3;
        auto p=plane(f,t,n);
        for(int z=0;z<L;++z) {
            double h=0,q=0;
            for(int x=0;x<V;++x) if(x/stride[n]%L==z) for(int d:{a,b}) {
                double v=loop(f,t,x,d)*(d==a?1.:-1.)/L;
                h+=v*loop(f,t,next(x,d==a?b:a),d);
                q+=v*loop(f,t,next(x,n),d);
            }
            if(std::abs(h-p.h[z])+std::abs(q-p.q[z])>2.e-12)
                throw std::runtime_error("six-grid full rooted loops");
        }
    }
    for(int z=0;z<L;++z) {
        Field hol=box.initialize(rng,false);
        for(int x=0;x<V;++x) if(x%L==0 && x/(L*L)==(z+2)%L)
            hol[edge(0,x,0)]=Q{-1,0,0,0};
        auto p=plane(hol,0,2);
        if(p.h[z]!=0 || p.q[(z+1)%L]!=-2*L || p.q[z]!=0
                || p.q[(z+L-2)%L]!=0 || p.q[(z+L-1)%L]!=0)
            throw std::runtime_error("six-grid far, near and reflected wall");
    }
}
template <class Array> void write(const Array& block) {
    std::cout.write(reinterpret_cast<const char*>(&block),sizeof(block));
}
void sample_frame(const Lattice& box,const Field& parent,int chain,int fr,int epochs,int leaves,U64 seed) {
    auto fp=paired::field_id(parent);
    write(std::array<double,2>{double(fp[0]),double(fp[1])});
    Field scratch=parent;
    int first=(chain+fr)%width;
    for(int b=0;b<blocks;++b) {
        int wall=first+b*width;
        Random rng(mix(seed+b));
        auto methods=slab(box,scratch,wall,epochs,leaves,rng);
        write(methods[0]); // five averaged interior slices, three magnetic polarizations
        Slice s;
        for(int n=0;n<3;++n) s[n]=plane(parent,wall,n);
        write(s);
    }
}
}
int main(int argc,char** argv) {
    using namespace six_strip;
    if(argc==2 && std::string(argv[1])=="--fixture") { geometry(); return 0; }
    if(argc!=9) return 2;
    int ch=std::stoi(argv[1]), frames=std::stoi(argv[2]), warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]), epochs=std::stoi(argv[5]), leaves=std::stoi(argv[6]);
    auto offset=paired::stream_offset(L,ch);
    Random rng(std::stoull(argv[7])+offset);
    auto seed=std::stoull(argv[8])+offset;
    Lattice box(L,N,true);
    auto f=box.initialize(rng,ch%2);
    for(int i=0;i<warm;++i) box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<stride;++j) box.sweep(f,beta,rng);
        sample_frame(box,f,ch,i,epochs,leaves,seed+1000ULL*i);
    }
    return std::cout.good()?0:3;
}
