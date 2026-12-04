// Reuse the exact original rooted-loop coordinates and the original conditional Wilson sweep.
#include "upstream47.hpp"

namespace residual {
using namespace signed_plane;
using Profile = std::array<double,6>; // F, two Q1s, two Q0s, forward unit cube.
using Line = std::array<Q,L>;

double winding(const Line& line) {
    Q product=identity;
    for(const Q& q:line) product=mul(product,q);
    return product[0];
}

double pair_mean(const Line& x,const Line& y,const Line& mx,const Line& my) {
    double result=0;
    for (int mask=0;mask<(1<<L);++mask) {
        Q a=identity,b=identity;
        for (int k=0;k<L;++k) {
            const bool first=mask&(1<<k);
            a=mul(a,first ? mx[k] : x[k]);
            b=mul(b,first ? y[k] : my[k]);
        }
        result+=a[0]*b[0];
    }
    return result/(1<<L);
}

std::array<double,4> integrated_pairs(const Lattice& box,const Field& f,int t,int n,int z) {
    constexpr std::array<int,3> stride={1,L,L*L};
    const int a=(n+1)%3,b=(n+2)%3;
    std::array<double,4> result{};
    for(int d:{a,b}) for(int j=0;j<L;++j) {
        std::array<Line,L> raw{},mean{};
        const int tangent=d==a ? b : a;
        for(int r=0;r<L;++r) {
            int x=stride[n]*((z+r)%L)+stride[tangent]*j;
            for(int k=0;k<L;++k,x=grid.next[x][d]) {
                const int e=edge(t,x,d);
                raw[r][k]=f[e];
                if(r) mean[r][k]=mean_link(box,f,e);
            }
        }
        const double sign=d==a?1.:-1.;
        result[0]+=sign*pair_mean(raw[1],raw[2],mean[1],mean[2]);
        result[1]+=sign*pair_mean(raw[3],raw[2],mean[3],mean[2]);
        result[2]+=sign*winding(raw[0])*winding(mean[1]);
        result[3]+=sign*winding(raw[0])*winding(mean[3]);
    }
    return result;
}

double unit_cube(const Field& f,int t,int n,int z) {
    constexpr std::array<int,3> stride={1,L,L*L};
    const int a=(n+1)%3,b=(n+2)%3,o=stride[n]*((z+1)%L);
    auto deficit=[&](int x,int d) {
        return 1-dot(mul(f[edge(t,x,d)],f[edge(t,grid.next[x][d],n)]),
                     mul(f[edge(t,x,n)],f[edge(t,grid.next[x][n],d)]));
    };
    return deficit(o,a)*deficit(grid.next[o][b],a)-deficit(o,b)*deficit(grid.next[o][a],b);
}

Profile branch_read(const Lattice& box,const Field& f,int t,int n,int z) {
    Profile result{};
    for(int k=1;k<=3;++k) {
        result[0]+=coefficients[k-1]*(magnetic(box,f,t+k,n,true)+magnetic(box,f,t-k,n,true))/2;
    }
    const auto q=integrated_pairs(box,f,t,n,z);
    std::copy(q.begin(),q.end(),result.begin()+1);
    result[5]=unit_cube(f,t,n,z);
    return result;
}

Profile average(const Lattice& box, Field& scratch,const Field& root,int t,int n,int z,U64 seed) {
    restore(scratch,root,t);
    Random rng(seed);
    Profile out{};
    int count=0;
    for(int j=1;j<=96;++j) {
        sweep(box,scratch,t,n,z,rng);
        if (j<32 || j%8!=0) continue;
        const auto obs=branch_read(box,scratch,t,n,z);
        for(unsigned k=0;k<obs.size();++k) out[k]+=obs[k];
        ++count;
    }
    assert_pins(scratch,root,t,n,z);
    if (count!=9) throw std::logic_error("conditional read count");
    for(auto& x:out) x/=count;
    return out;
}

void record(const Lattice& box,const Field& parent,int ch,int fr,U64 seed) {
    write(paired::field_id(parent));
    Field scratch=parent;
    for(int j=0;j<centers;++j) {
        const int t=(ch+fr)%spacing+j*spacing,n=(j+ch+fr)%3,z=(j+2*fr+ch)%4;
        const auto old=loops(box,parent,t,n,z,false);
        std::array<double,4> raw={old.h,old.q[0],old.q[2],unit_cube(parent,t,n,z)};
        write(raw);
        for(int leg=0;leg<3;++leg) write(average(box,scratch,parent,t,n,z,mix(seed+3*j+leg)));
    }
}

void checks() {
    Lattice box(L,N,true);
    Random rng(4718041);
    auto field=box.initialize(rng,true);
    const int n=2,t=8,z=1;
    auto q=integrated_pairs(box,field,t,n,z);
    auto old=loops(box,field,t,n,z,true);
    for(int k:{2,3}) if(std::abs(q[k]-old.q[k])>1e-12) throw std::logic_error("old-to-free cut");
    // Direct plaquette walks through both ends of an original spatial edge.
    int o=((z+1)%L)*L*L;
    double cube=0;
    for(int d:{0,1}) {
        auto walk=[&](int site){
            return mul(mul(mul(field[edge(t,site,d)],field[edge(t,grid.next[site][d],n)]),
                           inverse(field[edge(t,grid.next[site][n],d)])),inverse(field[edge(t,site,n)]))[0];
        };
        cube+=(d==0?1.:-1.)*(1-walk(o))*(1-walk(grid.next[o][1-d]));
    }
    if(std::abs(cube-unit_cube(field,t,n,z))>1e-12)throw std::logic_error("cube orientation");
    Line x{},y{};
    for(auto& v:x) v=rng.haar();
    for(auto& v:y) v=rng.haar();
    if(std::abs(pair_mean(x,y,x,y)-winding(x)*winding(y))>1e-14)
        throw std::logic_error("16 masks normalized");
    std::vector<Q> gauge(N*V);
    for(auto& v:gauge) v=rng.haar();
    auto img=field;
    for(int ti=0;ti<N;++ti)for(int site=0;site<V;++site)for(int d=0;d<4;++d){
        const int s=ti*V+site,next=d?ti*V+grid.next[site][d-1]:wrap(ti+1)*V+site;
        img[4*s+d]=mul(mul(gauge[s],field[4*s+d]),inverse(gauge[next]));
    }
    auto a=branch_read(box,field,t,n,z), b=branch_read(box,img,t,n,z);
    for(unsigned k=0;k<a.size();++k) if(std::abs(a[k]-b[k])>2e-11)throw std::logic_error("gauge");
}
}

int main(int argc,char** argv) {
    using namespace residual;
    if(argc==2 && std::string(argv[1])=="--fixture"){checks(); return 0;}
    if(argc!=5) return 2;
    const int ch=std::stoi(argv[1]),frames=std::stoi(argv[2]);
    const U64 offset=paired::stream_offset(L,ch);
    Random rng(std::stoull(argv[3])+offset);
    const U64 seed=std::stoull(argv[4])+offset;
    Lattice box(L,N,true);
    auto field=box.initialize(rng,ch%2);
    for(int j=0;j<480;++j)box.sweep(field,beta,rng);
    for(int fr=0;fr<frames;++fr) {
        for(int j=0;j<8;++j)box.sweep(field,beta,rng);
        record(box,field,ch,fr,seed+1000ULL*fr);
    }
    return std::cout?0:3;
}
