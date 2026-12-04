// Wilson ensemble and deterministic full-position winding correlations.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

namespace wall_read {
using boundary::Field;
using boundary::Lattice;
constexpr int L=4, N=288, V=L*L*L;
constexpr std::array<int,3> stride={1,L,L*L};
using Five=std::array<double,5>;
using Row=std::array<double,52>;

struct Grid {
    std::array<std::array<int,3>,V> next{};
    Grid() {
        for(int x=0;x<V;++x) for(int d=0;d<3;++d)
            next[x][d]=x+stride[d]*((x/stride[d])%L==L-1 ? 1-L : 1);
    }
};
const Grid grid;

double winding(const Field& field,int t,int site,int d) {
    Q loop=identity;
    for(int i=0;i<L;++i) {
        loop=mul(loop,field[4*(t*V+site)+1+d]);
        site=grid.next[site][d];
    }
    return loop[0];
}
struct Pairs {std::array<double,L> h{},q{};};

Pairs read(const Field& field,int t,int normal) {
    Pairs p;
    int a=(normal+1)%3,b=(normal+2)%3;
    for(int d:{a,b}) {
        int other=(d==a?b:a);
        double sign=d==a?1.:-1.;
        std::array<std::array<double,L>,L> w{};
        for(int z=0;z<L;++z) for(int j=0;j<L;++j)
            w[z][j]=winding(field,t,z*stride[normal]+j*stride[other],d);
        for(int z=0;z<L;++z) for(int j=0;j<L;++j) {
            p.h[z]+=sign*w[z][j]*w[z][(j+1)%L];
            p.q[z]+=sign*w[z][j]*w[(z+1)%L][j];
        }
    }
    return p;
}
Row observe(const Field& field) {
    Row row{};
    for(int t=0;t<N;++t) for(int n=0;n<3;++n) {
        Pairs p=read(field,t,n);
        for(int z=0;z<L;++z) {
            auto k=[z](int j){return (z+L+j)%L;};
            Five plus={p.h[z],p.h[k(1)],p.h[k(2)],p.q[z],p.q[k(1)]};
            Five minus={p.h[z],p.h[k(-1)],p.h[k(-2)],p.q[k(-1)],p.q[k(-2)]};
            for(int i=0;i<5;++i) for(int j=0;j<5;++j) {
                row[2+5*i+j]+=(plus[i]*plus[j]+minus[i]*minus[j])/2;
                row[27+5*i+j]+=(plus[i]*minus[j]+plus[j]*minus[i])/2;
            }
        }
    }
    for(int i=2;i<52;++i) row[i]/=N*3*L;
    row[0]=field[0][0];
    row[1]=field[73][1];
    return row;
}
void fixture() {
    Lattice box(L,N,true);
    Random rng(480084);
    Field f=box.initialize(rng,true);
    for(int t:{0,29}) for(int n=0;n<3;++n) {
        auto p=read(f,t,n);
        int a=(n+1)%3,b=(n+2)%3;
        for(int z=0;z<L;++z) {
            double h=0,q=0;
            for(int x=0;x<V;++x) if((x/stride[n])%L==z) for(int d:{a,b}) {
                int other=d==a?b:a;
                double base=(d==a?1.:-1.)*winding(f,t,x,d)/L;
                h+=base*winding(f,t,grid.next[x][other],d);
                q+=base*winding(f,t,grid.next[x][n],d);
            }
            if(std::abs(h-p.h[z])+std::abs(q-p.q[z])>1e-12)
                throw std::logic_error("winding layout");
        }
    }
    auto row=observe(f);
    for(int j=0;j<5;++j) for(int i:{0,2}) {
        if(std::abs(row[2+5*i+j]-row[27+5*i+j])>1e-12)
            throw std::logic_error("fixed spatial walls");
    }
}
}
int main(int argc,char** argv) {
    using namespace wall_read;
    if(argc==2 && std::string(argv[1])=="--geometry") {fixture();return 0;}
    if(argc!=6) return 2;
    int id=std::stoi(argv[1]), frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),step=std::stoi(argv[4]);
    Random rng(std::stoull(argv[5])+paired::stream_offset(L,id));
    Lattice box(L,N,true); auto field=box.initialize(rng,id%2);
    for(int t=0;t<warm;++t) box.sweep(field,2.299188,rng);
    for(int j=0;j<frames;++j) {
        for(int s=0;s<step;++s) box.sweep(field,2.299188,rng);
        auto row=observe(field);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
