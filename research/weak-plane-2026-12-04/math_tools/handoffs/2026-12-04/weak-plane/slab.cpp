#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

namespace slab {
using namespace prefix34;
using Row=std::array<double,21>;
double loop(const Geometry& geo,const Field& field,int t,int site,int ax,int nx,int az,int nz) {
    auto segment=[&](int& p,int a,int n) {
        Q value={1,0,0,0};
        for(int i=0;i<n;++i) {
            value=mul(value,field[spatial_edge(geo,t,p,a)]);
            p=geo.right[p][a];
        }
        return value;
    };
    int p=site,q=site;
    Q bottom=segment(p,ax,nx), right=segment(p,az,nz);
    Q left=segment(q,az,nz), top=segment(q,ax,nx);
    return dot(mul(bottom,right),mul(left,top));
}
Row measure(const Geometry& geo,const Lattice& box,const Field& field) {
    const int l=geo.l;
    const int width=std::max(1,(l+2)/4),depth=std::min(l/2,std::max(2,width));
    const int narrow=std::max(1,(l+4)/8),offset=l/2-depth;
    std::vector<double> g(nt*l),h(nt*l),target(nt),raw(nt);
    for(int t=0;t<nt;++t)for(int x=0;x<geo.v;++x) {
        int i=t*l+x/(l*l);
        g[i]+=(loop(geo,field,t,x,0,width,2,depth)-loop(geo,field,t,x,1,width,2,depth))/l;
        h[i]+=(loop(geo,field,t,x,0,depth,1,narrow)-loop(geo,field,t,x,1,depth,0,narrow))/l;
        int e=spatial_edge(geo,t,x,2);
        Q grad=minus(gradient(geo,field,t,x,0),gradient(geo,field,t,x,1));
        auto tip=staple(box,field,e);
        target[t]+=tip.scale*dot(grad,tip.h)/geo.root;
        raw[t]+=dot(grad,field[e])/geo.root;
    }
    Row out{};double weight=1./(nt*l);
    for(int t=0;t<nt;++t) {
        out[4]+=raw[t]*raw[wrap(t+2,nt)]/nt;
        for(int z=0;z<l;++z) {
            auto at=[&](int shift){return g[t*l+wrap(z+shift,l)];};
            double a=at(0),b=at(offset),c=h[t*l+z],ar=at(-depth),br=at(-depth-offset);
            for(int j=1;j<=2;++j) {
                double m=(target[wrap(t-j,nt)]+target[wrap(t+j,nt)])/2;
                out[j-1]+=a*m*weight;
                out[j+1]+=c*m*weight;
            }
            std::array<double,9> products={a*a,a*b,b*b,a*c,b*c,c*c,ar*a,(ar*b+br*a)/2,br*b};
            for(int j=0;j<9;++j)out[5+j]+=products[j]*weight;
            int shift=std::max(1,l/4);
            double k=h[t*l+wrap(z+shift,l)]-c,kr=h[t*l+wrap(z-shift,l)]-c;
            std::array<double,7> more={a*k,b*k,c*k,k*k,(ar*k+a*kr)/2,(br*k+b*kr)/2,kr*k};
            for(int j=0;j<7;++j)out[14+j]+=more[j]*weight;
        }
    }
    return out;
}
}
#ifndef SLAB_LIBRARY
int main(int argc,char** argv) {
    using namespace prefix34;
    if(argc==2 && std::string(argv[1])=="--check") {test_geometry();return 0;}
    if(argc!=5)return 2;
    int l=std::stoi(argv[1]),id=std::stoi(argv[2]),nf=std::stoi(argv[3]);
    auto base=std::stoull(argv[4]);
    if((l!=4&&l!=6)||nf<=0||id<0)return 2;
    Geometry g(l); Lattice box(l,nt,true);
    Random rng(base+1000000007ULL*l+1000003ULL*id); Field f=box.initialize(rng,id%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,rng);
    for(int j=0;j<nf;++j) {
        for(int i=0;i<5;++i)box.sweep(f,beta,rng);
        local::emit(slab::measure(g,box,f));
    }
    return std::cout.good()?0:3;
}
#endif
