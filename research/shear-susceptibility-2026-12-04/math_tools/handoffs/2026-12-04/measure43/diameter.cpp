// Independent spatial contraction of the same endpoint fields, using no Fourier phases.
#include "wave-reader.hpp"

namespace realspace {
using namespace shear;
Planes slice(const Reader& g, const Lattice& box, const Field& f, int t) {
    Field staples(4*g.v);
    for (int x=0; x<g.v; ++x) for (int d=1; d<=3; ++d)
        staples[4*x+d]=box.edge_staple(f,4*(t*g.v+x)+d);
    Planes planes(g.l);
    for (int x=0; x<g.v; ++x) {
        Three faces{};
        for (int k=0; k<3; ++k)
            faces[k]=g.face(f,staples,t,g.edges(t,x,k))[1];
        for (int normal=0; normal<3; ++normal) {
            int z=g.coordinate[x][normal];
            planes[z][normal]+=faces[(normal+2)%3]-faces[(normal+1)%3];
        }
    }
    return planes;
}

std::array<double,5> sample(const Reader& g, const Lattice& box, Field f,
                            int parity, int draws, U64 seed) {
    const auto id=paired::field_id(f);
    const int blocks=g.n/2, h=g.l/2;
    std::vector<Planes> averages(blocks,Planes(g.l));
    // Each separate interior starts in the original stationary conditional law.
    // Running all interiors at a draw before advancing any to the next draw
    // gives a different traversal from the Fourier observer.
    std::deque<Random> streams;
    for (int b=0; b<blocks; ++b) streams.emplace_back(mix(seed+b));
    for (int j=0; j<draws; ++j) for (int b=0; b<blocks; ++b) {
        const int boundary=(2*b+parity)%g.n;
        if (j) g.step(box,f,boundary,streams[b]);
        const auto planes=slice(g,box,f,(boundary+1)%g.n);
        for (int z=0; z<g.l; ++z) for (int d=0; d<3; ++d)
            averages[b][z][d]+=planes[z][d]/draws;
    }
    double opposite=0., rest=0., same=0.;
    for (int b=0; b<blocks; ++b) for (int d=0; d<3; ++d) {
        const auto& x=averages[b];
        const auto& y=averages[(b+1)%blocks];
        double sx=0.,sy=0.;
        for (int z=0; z<g.l; ++z) {
            opposite+=x[z][d]*y[(z+h)%g.l][d];
            same+=x[z][d]*y[z][d];
            sx+=x[z][d]; sy+=y[z][d];
        }
        rest+=sx*sy;
    }
    double denom=3.*blocks*g.v;
    return {opposite*g.l/denom,rest/denom,same*g.l/denom,id[0],id[1]};
}
}

int main(int argc, char** argv) {
    using namespace shear;
    if (argc==2 && std::string(argv[1])=="--check") { check(); return 0; }
    if (argc!=10) return 2;
    int l=std::stoi(argv[1]), n=std::stoi(argv[2]), chain=std::stoi(argv[3]);
    int frames=std::stoi(argv[4]), warm=std::stoi(argv[5]), stride=std::stoi(argv[6]), draws=std::stoi(argv[7]);
    if (l<4 || l%2 || n<4 || n%2 || frames<1 || draws<1 || warm<0 || stride<0 || chain<0) return 2;
    U64 offset=10000000019ULL*n+1000000007ULL*l+1000003ULL*chain;
    U64 outer=std::stoull(argv[8])+offset, inner=std::stoull(argv[9])+offset;
    Reader g(l,n);
    Lattice box(l,n,true);
    Random rng(outer);
    Field f=box.initialize(rng,chain%2);
    for (int s=0;s<warm;++s) box.sweep(f,beta,rng);
    for (int j=0;j<frames;++j) {
        for (int s=0;s<stride;++s) box.sweep(f,beta,rng);
        auto row=realspace::sample(g,box,f,(chain+j)%2,draws,inner+1000ULL*j);
        std::cout.write(reinterpret_cast<const char*>(row.data()),row.size()*sizeof(double));
    }
    return std::cout.good()?0:3;
}
