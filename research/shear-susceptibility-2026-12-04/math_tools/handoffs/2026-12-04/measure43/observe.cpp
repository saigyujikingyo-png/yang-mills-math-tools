// Width-two conditional estimates of the original periodic SU(2) magnetic shear.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

#include <deque>
#include <numeric>

namespace shear {
using boundary::Field;
using boundary::Lattice;
using Three = std::array<double, 3>;
constexpr double beta = 2.299188;
#include "four-links.hpp"

using Complex = std::complex<double>;
using Waves = std::vector<std::array<Complex, 3>>;
using Planes = std::vector<std::array<double, 3>>;

struct Reader {
    int l, n, v, modes;
    std::vector<std::array<int, 3>> right, coordinate;
    std::vector<Complex> phases;

    Reader(int side, int times): l(side), n(times), v(l*l*l), modes(l/2+1),
        right(v), coordinate(v), phases(modes*l) {
        for (int x=0; x<v; ++x) {
            int stride=1;
            for (int d=0; d<3; ++d) {
                coordinate[x][d]=x/stride%l;
                right[x][d]=x+(coordinate[x][d]==l-1 ? 1-l : 1)*stride;
                stride*=l;
            }
        }
        for (int m=0; m<modes; ++m) for (int z=0; z<l; ++z)
            phases[m*l+z]=std::polar(1.,2*std::acos(-1.)*m*z/l);
    }

    std::array<int,4> edges(int t, int x, int normal) const {
        const int a=(normal+1)%3, b=(normal+2)%3, base=t*v;
        return {4*(base+x)+1+a,4*(base+right[x][a])+1+b,
                4*(base+x)+1+b,4*(base+right[x][b])+1+a};
    }

    // Remove the one shared Wilson face from all four six-staple fields.
    // The other faces each meet at most one of these four released links.
    std::array<double,2> face(const Field& f, const Field& staples, int t,
                              const std::array<int,4>& e) const {
        const Q &a=f[e[0]], &b=f[e[1]], &c=f[e[2]], &d=f[e[3]];
        Q ab=mul(a,b), cd=mul(c,d);
        std::array<Q,4> own{mul(cd,inverse(b)),mul(inverse(a),cd),
                            mul(ab,inverse(d)),mul(inverse(c),ab)};
        for (int j=0; j<4; ++j) {
            const Q& h=staples[e[j]-4*t*v];
            for (int k=0; k<4; ++k) own[j][k]=h[k]-own[j][k];
        }
        return {dot(ab,cd),conditional(own[0],own[1],own[2],own[3])};
    }

    Waves transform(const Planes& plane) const {
        Waves result(modes);
        const double scale=1./std::sqrt(static_cast<double>(v));
        for (int m=0; m<modes; ++m) for (int z=0; z<l; ++z) {
            const Complex weight=scale*phases[m*l+z];
            for (int d=0; d<3; ++d) result[m][d]+=weight*plane[z][d];
        }
        return result;
    }

    std::pair<Waves,Waves> slice(const Lattice& box, const Field& f, int t,
                                 double& plaquette, double& centered) const {
        Field staples(4*v);
        for (int x=0; x<v; ++x) for (int d=1; d<=3; ++d)
            staples[4*x+d]=box.edge_staple(f,4*(t*v+x)+d);
        Planes raw(l), integrated(l);
        for (int x=0; x<v; ++x) {
            std::array<std::array<double,2>,3> p;
            for (int d=0; d<3; ++d) {
                p[d]=face(f,staples,t,edges(t,x,d));
                plaquette+=p[d][0]/(3*v);
            }
            for (int d=0; d<3; ++d) {
                const int a=(d+1)%3, b=(d+2)%3, z=coordinate[x][d];
                raw[z][d]+=p[b][0]-p[a][0];
                integrated[z][d]+=p[b][1]-p[a][1];
            }
        }
        for (int d=0; d<3; ++d) {
            double total=0., residual=0.;
            for (const auto& plane:raw) total+=plane[d];
            for (const auto& plane:raw) residual+=plane[d]-total/l;
            centered=std::max(centered,std::abs(residual)/std::sqrt(v));
        }
        return {transform(raw),transform(integrated)};
    }

    void step(const Lattice& box, Field& f, int boundary, Random& rng) const {
        const int free=(boundary+1)%n;
        for (int x=0; x<v; ++x) box.update_edge(f,4*(boundary*v+x),beta,rng);
        for (int x=0; x<v; ++x) for (int d=0; d<4; ++d)
            box.update_edge(f,4*(free*v+x)+d,beta,rng);
    }
};

using U64 = unsigned long long;
U64 mix(U64 x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}

std::vector<double> sample(const Reader& g, const Lattice& box, const Field& parent,
                           int parity, int draws, U64 seed) {
    const int blocks=g.n/2, modes=g.modes;
    Field f=parent;
    std::vector<Waves> first(blocks), raw(blocks), average(blocks,Waves(modes));
    double mean_face=0., centered=0.;
    for (int b=0; b<blocks; ++b) {
        const int boundary=(2*b+parity)%g.n;
        Random rng(mix(seed+b));
        for (int j=0; j<draws; ++j) {
            if (j) g.step(box,f,boundary,rng);
            double face_sum=0.;
            auto values=g.slice(box,f,(boundary+1)%g.n,face_sum,centered);
            if (!j) {
                mean_face+=face_sum/blocks;
                raw[b]=values.first;
                first[b]=values.second;
            }
            for (int m=0; m<modes; ++m) for (int d=0; d<3; ++d)
                average[b][m][d]+=values.second[m][d]/double(draws);
        }
    }
    std::vector<double> rows(5*modes+4);
    const double norm=1./(3*blocks);
    for (int b=0; b<blocks; ++b) {
        const int next=(b+1)%blocks;
        for (int m=0; m<modes; ++m) for (int d=0; d<3; ++d) {
            const Complex prod=std::conj(average[b][m][d])*average[next][m][d];
            rows[m]+=norm*prod.real();
            rows[modes+m]+=norm*(std::conj(first[b][m][d])*first[next][m][d]).real();
            rows[2*modes+m]+=norm*(std::conj(raw[b][m][d])*raw[next][m][d]).real();
            rows[3*modes+m]+=norm*std::norm(raw[b][m][d]);
            rows[4*modes+m]+=norm*prod.imag();
        }
    }
    auto fingerprint=paired::field_id(parent);
    rows[5*modes]=mean_face;
    rows[5*modes+1]=centered;
    rows[5*modes+2]=fingerprint[0];
    rows[5*modes+3]=fingerprint[1];
    return rows;
}

void check() {
    Lattice box(4,8,true);
    box.check();
    Reader g(4,8);
    Random rng(947813543);
    Field f=box.initialize(rng,true), rotated=f;
    std::vector<Q> gauge(g.n*g.v);
    for (auto& x:gauge) x=rng.haar();
    for (int t=0; t<g.n; ++t) for (int x=0; x<g.v; ++x) for (int d=0; d<4; ++d) {
        int i=t*g.v+x, j=d ? t*g.v+g.right[x][d-1] : ((t+1)%g.n)*g.v+x;
        rotated[4*i+d]=mul(mul(gauge[i],f[4*i+d]),inverse(gauge[j]));
    }
    double face=0., centered=0.;
    auto s=g.slice(box,f,3,face,centered);
    auto transformed=g.slice(box,rotated,3,face,centered);
    Waves direct(g.modes);
    for (int x=0; x<g.v; ++x) for (int d=0; d<3; ++d) {
        const int a=(d+1)%3,b=(d+2)%3;
        // Independent loop multiplication in the requested anchored tangent/normal order.
        auto raw=[&](int i,int j) {
            auto link=[&](int site,int axis) {return f[4*(3*g.v+site)+1+axis];};
            return mul(mul(mul(link(x,i),link(g.right[x][i],j)),
                           inverse(link(g.right[x][j],i))),inverse(link(x,j)))[0];
        };
        for (int m=0; m<g.modes; ++m)
            direct[m][d]+=(raw(a,d)-raw(b,d))*g.phases[m*g.l+g.coordinate[x][d]]/std::sqrt(g.v);
    }
    for (int m=0; m<g.modes; ++m) for (int d=0; d<3; ++d)
        if (std::abs(direct[m][d]-s.first[m][d])>1.e-12 ||
            std::abs(s.first[m][d]-transformed.first[m][d])>1.e-12 ||
            std::abs(s.second[m][d]-transformed.second[m][d])>1.e-12)
            throw std::logic_error("gauge or direct Fourier comparison");
    if (centered>1.e-12) throw std::logic_error("centering did not kill the zero mode");
    Field left=f,both=f;
    Random r1(481),r2(481),other(932);
    g.step(box,left,0,r1);
    g.step(box,both,2,other);
    g.step(box,both,0,r2);
    for (int t=0; t<2; ++t) for (int x=0; x<g.v; ++x) for (int d=0; d<4; ++d) {
        int i=4*(t*g.v+x)+d;
        if (left[i]!=both[i] || (!t && d && both[i]!=f[i]))
            throw std::logic_error("conditional blocks or fixed wall");
    }
}
} // namespace shear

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
        auto row=sample(g,box,f,(chain+j)%2,draws,inner+1000ULL*j);
        std::cout.write(reinterpret_cast<const char*>(row.data()),row.size()*sizeof(double));
    }
    return std::cout.good()?0:3;
}
