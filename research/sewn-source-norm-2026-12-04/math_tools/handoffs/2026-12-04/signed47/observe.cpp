// Both historical fixed cuts, on the same parent and two independent old-plane branches.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

namespace signed_plane {
using boundary::Field;
using boundary::Lattice;
using U64 = std::uint64_t;
constexpr int L=4, V=64, N=288, centers=16, spacing=18, span=6;
constexpr double beta=2.299188;
constexpr std::array<double,3> coefficients{1./256,-44./256,1.};
using Arm=std::array<double,10>; // +/- 1,2,3 then Q1 forward/reflected, Q0 forward/reflected.
using Raw=std::array<double,9>; // old h, Q1 and Q0 forward, +/- 1,2,3.
struct Grid {
    std::array<std::array<int,3>,V> coord{},next{};
    Grid() {
        for(int x=0;x<V;++x) for(int d=0,j=1;d<3;++d,j*=L) {
            coord[x][d]=x/j%L;
            next[x][d]=x+j*(coord[x][d]==L-1 ? 1-L : 1);
        }
    }
} grid;
int wrap(int t) {return (N+t)%N;}
int edge(int t,int x,int d) {return 4*(V*wrap(t)+x)+1+d;}
U64 mix(U64 value) {
    value+=0x9e3779b97f4a7c15ULL;
    value=(value^(value>>30))*0xbf58476d1ce4e5b9ULL;
    value=(value^(value>>27))*0x94d049bb133111ebULL;
    return value^(value>>31);
}
Q mean_link(const Lattice& box,const Field& field,int index) {
    Q staple=box.edge_staple(field,index);
    const double norm=std::sqrt(dot(staple,staple));
    if(norm==0) return Q{};
    const double k=beta*norm;
    double ratio=0;
    for(int j=36;j>=1;--j) ratio=k/(2*(j+1)+k*ratio);
    for(double& x:staple) x*=ratio/norm;
    return staple;
}
double magnetic(const Lattice& box,const Field& f,int t,int n,bool integrated) {
    const int a=(n+1)%3,b=(n+2)%3;
    std::array<Q,V> normal{};
    for(int x=0;x<V;++x) {
        const int e=edge(t,x,n);
        normal[x]=integrated ? mean_link(box,f,e) : f[e];
    }
    double result=0;
    for(int d:{a,b}) for(int x=0;x<V;++x) {
        const int xd=grid.next[x][d],xn=grid.next[x][n];
        const Q& lo=f[edge(t,x,d)],hi=f[edge(t,xn,d)];
        const Q& nl=f[edge(t,x,n)],nr=f[edge(t,xd,n)];
        const double plaquette=(dot(mul(lo,normal[xd]),mul(nl,hi))
                               +dot(mul(lo,nr),mul(normal[x],hi)))/2;
        result+=(d==a ? plaquette : -plaquette);
    }
    return result/8;
}
struct Loops {
    double h=0;
    std::array<double,4> q{};
};
Loops loops(const Lattice& box,const Field& f,int t,int n,int z,bool integrated) {
    Loops result;
    const int a=(n+1)%3,b=(n+2)%3;
    constexpr std::array<int,3> axis_stride={1,L,L*L};
    for(int d:{a,b}) {
        const int tangent=d==a?b:a;
        const double sign=d==a?1.:-1.;
        double w[L][L]{},m[L][L]{};
        for(int i=0;i<L;++i) for(int j=0;j<L;++j) {
            int x=axis_stride[n]*((z+i)%L)+axis_stride[tangent]*j;
            Q direct=identity,average=identity;
            for(int k=0;k<L;++k,x=grid.next[x][d]) {
                const int e=edge(t,x,d);
                direct=mul(direct,f[e]);
                if(integrated && i) average=mul(average,mean_link(box,f,e));
            }
            w[i][j]=direct[0];
            m[i][j]=integrated && i ? average[0] : w[i][j];
        }
        for(int j=0;j<L;++j) {
            result.h+=sign*w[0][j]*w[0][(j+1)%L];
            result.q[0]+=sign*(m[1][j]*w[2][j]+w[1][j]*m[2][j])/2;
            result.q[1]+=sign*(m[3][j]*w[2][j]+w[3][j]*m[2][j])/2;
            result.q[2]+=sign*w[0][j]*m[1][j];
            result.q[3]+=sign*w[0][j]*m[3][j];
        }
    }
    return result;
}
Arm read(const Lattice& box,const Field& f,int t,int n,int z,bool integrated) {
    Arm out{};
    for(int j=1;j<=3;++j) {
        out[j-1]=magnetic(box,f,t+j,n,integrated);
        out[3+j-1]=magnetic(box,f,t-j,n,integrated);
    }
    const auto q=loops(box,f,t,n,z,integrated);
    std::copy(q.q.begin(),q.q.end(),out.begin()+6);
    return out;
}
void sweep(const Lattice& box,Field& f,int t,int n,int z,Random& rng) {
    for(int i=-span;i<span;++i) for(int x=0;x<V;++x) {
        const int ti=wrap(t+i),e=4*(ti*V+x);
        box.update_edge(f,e,beta,rng);
        if(i!=-span && (i || grid.coord[x][n]!=z))
            for(int d=1;d<=3;++d) box.update_edge(f,e+d,beta,rng);
    }
}
void restore(Field& f,const Field& parent,int t) {
    for(int i=-span;i<=span;++i) {
        const int e=4*V*wrap(t+i);
        std::copy_n(parent.begin()+e,4*V,f.begin()+e);
    }
}
void assert_pins(const Field& f,const Field& root,int t,int n,int z) {
    for(int x=0;x<V;++x) for(int d=0;d<3;++d) {
        for(int end:{t-span,t+span}) {
            const int e=edge(end,x,d);
            if(f[e]!=root[e]) throw std::logic_error("time pin moved");
        }
        if(grid.coord[x][n]==z && f[edge(t,x,d)]!=root[edge(t,x,d)])
            throw std::logic_error("old plane moved");
    }
}
Arm branch(const Lattice& box,Field& f,const Field& root,int t,int n,int z,U64 seed) {
    restore(f,root,t);
    Random rng(seed);
    Arm total{};
    int reads=0;
    for(int j=1;j<=32;++j) {
        sweep(box,f,t,n,z,rng);
        if(j>=12 && j%2==0) {
            const auto values=read(box,f,t,n,z,true);
            for(unsigned k=0;k<total.size();++k) total[k]+=values[k];
            ++reads;
        }
    }
    assert_pins(f,root,t,n,z);
    if(reads!=11) throw std::logic_error("wrong number of reads");
    for(double& x:total) x/=reads;
    return total;
}
template<class T> void write(const T& values) {
    std::cout.write(reinterpret_cast<const char*>(values.data()),values.size()*sizeof(double));
}
void frame(const Lattice& box,const Field& parent,int ch,int fr,U64 seed) {
    const auto fingerprint=paired::field_id(parent);
    const std::array<double,2> id={double(fingerprint[0]),double(fingerprint[1])};
    write(id);
    Field scratch=parent;
    for(int j=0;j<centers;++j) {
        const int t=(ch+fr)%spacing+j*spacing,n=(j+ch+fr)%3,z=(j+2*fr+ch)%4;
        const auto val=read(box,parent,t,n,z,false);
        const auto obs=loops(box,parent,t,n,z,false);
        Raw raw={obs.h,obs.q[0],obs.q[2]};
        std::copy_n(val.begin(),6,raw.begin()+3);
        write(raw);
        for(U64 leg:{0ULL,1ULL})
            write(branch(box,scratch,parent,t,n,z,mix(seed+2*j+leg)));
    }
}
// Slow direct walks use every base on the old plane and the defining 1/L normalization.
std::array<double,5> direct_loops(const Field& f,int t,int n,int z) {
    auto winding=[&](int x,int d) {
        Q q=identity;
        for(int i=0;i<L;++i,x=grid.next[x][d]) q=mul(q,f[edge(t,x,d)]);
        return q[0];
    };
    const int a=(n+1)%3,b=(n+2)%3;
    std::array<double,5> out{};
    for(int x=0;x<V;++x) if(grid.coord[x][n]==z) for(int d:{a,b}) {
        const int y1=grid.next[x][n],y2=grid.next[y1][n],y3=grid.next[y2][n];
        const double sign=(d==a?1.:-1.)/L;
        const double u=winding(x,d),v=winding(y1,d),w=winding(y2,d),s=winding(y3,d);
        out[0]+=sign*u*winding(grid.next[x][d==a?b:a],d);
        out[1]+=sign*v*w;out[2]+=sign*s*w;out[3]+=sign*u*v;out[4]+=sign*u*s;
    }
    return out;
}
void fixtures() {
    Lattice box(L,N,true);
    Random rng(4704713);
    auto f=box.initialize(rng,true),transformed=f;
    const int t=1,n=2,z=0;
    for(int axis=0;axis<3;++axis) for(int plane=0;plane<L;++plane) {
        const auto direct=direct_loops(f,t,axis,plane);
        const auto quick=loops(box,f,t,axis,plane,false);
        if(std::abs(direct[0]-quick.h)>1e-12) throw std::logic_error("raw h");
        for(int k=0;k<4;++k) if(std::abs(direct[1+k]-quick.q[k])>1e-12)
            throw std::logic_error("raw loop location");
        const int a=(axis+1)%3,b=(axis+2)%3;
        double independent=0;
        for(int x=0;x<V;++x) for(int d:{a,b}) {
            const Q walk=mul(mul(mul(f[edge(t,x,d)],f[edge(t,grid.next[x][d],axis)]),
                                 inverse(f[edge(t,grid.next[x][axis],d)])),inverse(f[edge(t,x,axis)]));
            independent+=(d==a?1.:-1.)*walk[0]/8;
        }
        if(std::abs(magnetic(box,f,t,axis,false)-independent)>1e-12)
            throw std::logic_error("magnetic orientation/normalization");
    }
    std::vector<Q> gauge(N*V);
    for(auto& g:gauge) g=rng.haar();
    for(int ti=0;ti<N;++ti) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
        const int s=ti*V+x;
        const int next=d ? ti*V+grid.next[x][d-1] : wrap(ti+1)*V+x;
        transformed[4*s+d]=mul(mul(gauge[s],f[4*s+d]),inverse(gauge[next]));
    }
    for(bool integrated:{false,true}) {
        auto before=read(box,f,t,n,z,integrated),after=read(box,transformed,t,n,z,integrated);
        for(unsigned k=0;k<before.size();++k)
            if(std::abs(before[k]-after[k])>1e-11) throw std::logic_error("gauge fixture");
    }
    auto reflected=f;
    auto mirror=[&](int x) {return grid.coord[x][0]+L*grid.coord[x][1]+L*L*((L-grid.coord[x][2])%L);};
    for(int ti=0;ti<N;++ti) for(int x=0;x<V;++x) {
        for(int d=0;d<3;++d) {
            if(d!=n) reflected[edge(ti,mirror(x),d)]=f[edge(ti,x,d)];
            else reflected[edge(ti,mirror(grid.next[x][n]),n)]=inverse(f[edge(ti,x,n)]);
        }
        reflected[4*(ti*V+mirror(x))]=f[4*(ti*V+x)];
    }
    for(bool integrated:{false,true}) {
        auto original=loops(box,f,t,n,z,integrated),image=loops(box,reflected,t,n,z,integrated);
        if(std::abs(original.h-image.h)>1e-12) throw std::logic_error("h reflection");
        for(int k=0;k<4;++k) if(std::abs(original.q[k]-image.q[k^1])>1e-11)
            throw std::logic_error("Q reflection");
    }
    auto hol=box.initialize(rng,false);
    // Only direction a on z+2 has winding -1, distinguishing (1,2) from (0,1).
    for(int x=0;x<V;++x)
        if(grid.coord[x][0]==0 && grid.coord[x][2]==2) hol[edge(t,x,0)]=Q{-1,0,0,0};
    auto separation=loops(box,hol,t,n,z,false);
    if(separation.h!=0 || separation.q[0]!=-2*L || separation.q[2]!=0)
        throw std::logic_error("adjacent versus original single cut");
    auto changed=f;
    sweep(box,changed,t,n,z,rng);
    assert_pins(changed,f,t,n,z);
    if(loops(box,changed,t,n,z,false).h!=loops(box,f,t,n,z,false).h)
        throw std::logic_error("h moved");
}
}
int main(int argc,char** argv) {
    using namespace signed_plane;
    if(argc==2 && std::string(argv[1])=="--fixture") {fixtures();return 0;}
    if(argc!=7) return 2;
    const int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    const U64 offset=paired::stream_offset(L,chain);
    Random rng(std::stoull(argv[5])+offset);
    const U64 seed=std::stoull(argv[6])+offset;
    Lattice lattice(L,N,true);
    auto parent=lattice.initialize(rng,chain%2);
    for(int k=0;k<warm;++k) lattice.sweep(parent,beta,rng);
    for(int fr=0;fr<frames;++fr) {
        for(int k=0;k<stride;++k) lattice.sweep(parent,beta,rng);
        frame(lattice,parent,chain,fr,seed+1000ULL*fr);
    }
    return std::cout ? 0 : 3;
}
