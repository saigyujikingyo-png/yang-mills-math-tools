// Finite physical squares on two lattice spacings, with signed axial shear.
#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

namespace cone42 {
using Groups = std::array<double,4>;
struct Grid {
    int side, period, volume, size;
    Grid(int l,int n):side(l),period(n),volume(l*l*l),size(volume*n) {}
    int step(int x,int axis,int shift) const {
        int stride[4]={volume,1,side,side*side};
        int s=stride[axis], len=axis==0?period:side, pos=(x/s)%len;
        return x+(prefix34::wrap(pos+shift,len)-pos)*s;
    }
};
int interval_gap(int a,int b,int c,int e,int length) {
    int best=length;
    for(int x=a;x<=b;++x) for(int y=c;y<=e;++y) {
        int v=prefix34::wrap(y-x,length);
        best=std::min(best,std::min(v,length-v));
    }
    return best;
}
double mean_scale(double coupling,const Q& h) {
    double square=coupling*coupling*dot(h,h),den=2.*53;
    for(int n=52;n>=2;--n) den=2.*n+square/den;
    return coupling/den;
}
struct PathRead { Q raw,mean; };

struct FaceReader {
    Grid grid;
    int width;
    const Field& field;
    std::vector<Q> conditional;
    std::vector<local::Link> unit;
    FaceReader(const Grid& geom,int d,double coupling,const Lattice& box,const Field& f):
        grid(geom),width(d),field(f),conditional(f.size()),unit(f.size()) {
        for(int e=0;e<int(f.size());++e) {
            Q h=box.edge_staple(f,e);
            double scale=mean_scale(coupling,h);
            for(int j=0;j<4;++j) conditional[e][j]=scale*h[j];
            unit[e]={h,scale};
        }
    }
    PathRead path(int s,int a) const {
        int next=grid.step(s,a,1);
        return {mul(field[4*s+a],field[4*next+a]),
                mul(conditional[4*s+a],conditional[4*next+a])};
    }
    std::array<double,2> face(int s,int a,int b) const {
        int sa=grid.step(s,a,width),sb=grid.step(s,b,width);
        if(width==1) {
            auto q=local::read(field,unit,4*s+a,4*sa+b,4*s+b,4*sb+a);
            return {q[0],q[2]};
        }
        auto left=path(s,a),top=path(sa,b),bottom=path(s,b),right=path(sb,a);
        double raw=dot(mul(left.raw,top.raw),mul(bottom.raw,right.raw));
        double first=dot(mul(left.mean,top.raw),mul(bottom.raw,right.mean));
        double second=dot(mul(left.raw,top.mean),mul(bottom.mean,right.raw));
        return {raw,(first+second)/2};
    }
    std::array<double,20> sample() const {
        std::array<double,20> out{};
        for(int z=1;z<=3;++z) {
            int x=z%3+1,y=x%3+1;
            std::vector<Groups> raw(grid.size),mean(grid.size);
            for(int i=0;i<grid.size;++i) for(int a:{x,y}) for(int b:{0,z}) {
                auto q=face(i,a,b);
                double w=(a==x?.25:-.25);
                int group=(b==0?1:3);
                int ia=grid.step(i,a,width),ib=grid.step(i,b,width);
                for(int j:{i,ia}){raw[j][group]+=w*q[0];mean[j][group]+=w*q[1];}
                for(int j:{ib,grid.step(ia,b,width)}){raw[j][group-1]+=w*q[0];mean[j][group-1]+=w*q[1];}
            }
            std::vector<double> r(grid.size),m(grid.size);
            for(int i=0;i<grid.size;++i) for(int a=0;a<4;++a) { r[i]+=raw[i][a];m[i]+=mean[i][a]; }
            int lo[4]={-width,0,0,0},hi[4]={0,width,0,0};
            int zl[4]={0,0,-width,0},zh[4]={0,0,0,width};
            for(int n=2;n<=6;++n) for(int shift:{0,1}) for(int sign:{-1,1}) {
                int col=(n-2)*2+shift, t=n*width, dz=shift*width*sign;
                int mode[4][4];
                for(int a=0;a<4;++a)for(int b=0;b<4;++b)
                    mode[a][b]=std::max(interval_gap(lo[a],hi[a],t+lo[b],t+hi[b],grid.period),
                                        interval_gap(zl[a],zh[a],dz+zl[b],dz+zh[b],grid.side));
                for(int i=0;i<grid.size;++i) {
                    int j=grid.step(grid.step(i,0,t),z,dz);
                    double rawprod=r[i]*r[j],prod=m[i]*m[j];
                    if(t<2*width+2) {
                        prod=0;
                        for(int a=0;a<4;++a)for(int b=0;b<4;++b) {
                            if(mode[a][b]>=2) prod+=mean[i][a]*mean[j][b];
                            else if(mode[a][b]==1) prod+=(mean[i][a]*raw[j][b]+raw[i][a]*mean[j][b])/2;
                            else prod+=raw[i][a]*raw[j][b];
                        }
                    }
                    out[col]+=prod;out[col+10]+=rawprod;
                }
            }
        }
        for(double& v:out) v/=6.*grid.size;
        return out;
    }
};
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--check") {
        int l=8,n=16;
        cone42::Grid g(l,n);
        Lattice box(l,n,true);
        Random rng(42001557);
        auto field=box.initialize(rng,false);
        const double theta=.172;
        for(int i=0;i<g.size;++i) {
            double angle=theta*(i/g.volume);
            field[4*i+1]={std::cos(angle),std::sin(angle),0.,0.};
        }
        auto transformed=field;
        std::vector<Q> gauge(g.size);
        for(auto& q:gauge)q=rng.haar();
        for(int i=0;i<g.size;++i) for(int a=0;a<4;++a)
            transformed[4*i+a]=mul(mul(gauge[i],field[4*i+a]),inverse(gauge[g.step(i,a,1)]));
        for(int width:{1,2}) {
            double coupling=width==1?beta:2.510363;
            cone42::FaceReader first(g,width,coupling,box,field),second(g,width,coupling,box,transformed);
            for(int i=0;i<g.volume;i+=17) for(int a:{1,2}) for(int b:{0,3}) {
                auto x=first.face(i,a,b),y=second.face(i,a,b);
                double want=a==1 && b==0?std::cos(theta*width*width):1.;
                if(std::abs(x[0]-want)>1e-13 || std::abs(x[1]-y[1])>5e-13 || std::abs(x[0]-y[0])>5e-13)
                    throw std::logic_error("physical square orientation or gauge fixture");
            }
        }
        return 0;
    }
    if(argc!=9)return 2;
    int l=std::stoi(argv[1]),n=std::stoi(argv[2]),d=std::stoi(argv[3]);
    int chain=std::stoi(argv[4]),count=std::stoi(argv[5]),warm=std::stoi(argv[6]),stride=std::stoi(argv[7]);
    if((d!=1&&d!=2)||l<4*d||n<16*d||count<1||warm<0||stride<1)return 2;
    double coupling=(d==1?beta:2.510363);
    Random rng(std::stoull(argv[8])+1000000007ULL*l+1000003ULL*chain);
    Lattice box(l,n,true);auto field=box.initialize(rng,chain%2);
    for(int k=0;k<warm;++k)box.sweep(field,coupling,rng);
    for(int frame=0;frame<count;++frame){
        for(int j=0;j<stride;++j)box.sweep(field,coupling,rng);
        local::emit(cone42::FaceReader(cone42::Grid(l,n),d,coupling,box,field).sample());
    }
    return std::cout.good()?0:4;
}

