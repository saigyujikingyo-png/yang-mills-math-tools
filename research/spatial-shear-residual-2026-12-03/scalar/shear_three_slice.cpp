// Reuse the archived Wilson action, RNG and independent 15-column observer.
#include "seam_observer.hpp"

namespace {
constexpr int degree = 12;
int wrap(int t) { return (t + period) % period; }

void three_slice(const boundary::Field& field) {
    std::array<Slice, 2> central{}, product{};
    Slice electric{}, bond{}, source{};
    for (int s = 0; s < volume * period; ++s) {
        int t = s / volume;
        for (int dir : {1, 2}) {
            auto loops = [&](int site) {
                int right = move(site, dir, 1), up = move(site, 3, 1);
                int up2 = move(up, 3, 1), right_up = move(right, 3, 1);
                Q lo = mul(field[4*site+dir], field[4*right+3]);
                Q a_back = mul(field[4*site+3], field[4*up+dir]);
                Q b_front = mul(field[4*up+dir], field[4*right_up+3]);
                Q b_back = mul(field[4*up+3], field[4*up2+dir]);
                return std::array<double,3>{dot(lo,a_back), dot(b_front,b_back),
                       dot(mul(lo,field[4*right_up+3]),mul(field[4*site+3],b_back))};
            };
            double sign = dir == 1 ? 1. : -1.;
            auto center = loops(s), left = loops(move(s,0,-1)), right = loops(move(s,0,1));
            central[0][t] += sign * center[0] / volume;
            central[1][t] += sign * center[2] / volume;
            product[0][t] += sign * (left[1]*right[2]+right[1]*left[2]) / (4*volume);
            product[1][t] += sign * (left[0]*right[1]+right[0]*left[1]) / (4*volume);
            electric[t] += sign*dot(mul(field[4*s],field[4*move(s,0,1)+dir]),
                                    mul(field[4*s+dir],field[4*move(s,dir,1)])) / volume;
        }
    }
    for (int t=0; t<period; ++t)
        bond[t] = electric[t]+(central[0][t]+central[0][wrap(t+1)])/2;
    for (int t=0; t<period; ++t) source[t] = bond[t]-bond[wrap(t+1)];
    auto emit = [&](auto fun) {
        double sum=0;
        for (int t=0; t<period; ++t) sum += fun(t);
        std::cout << ',' << sum*volume/period;
    };
    for (int kind=0; kind<2; ++kind) {
        const auto& f=central[kind];
        const auto& g=product[kind];
        for (int j=0; j<=degree; ++j)
            emit([&](int t){return (f[wrap(t-2*j)]+f[wrap(t+2*j)])*g[t]/2;});
        emit([&](int t){return f[t]*f[t];});
        emit([&](int t){return g[t]*g[t];});
        for (int j : {0,1,2,5})
            emit([&](int t){return f[t]*(source[wrap(t+j)]-source[wrap(t-j-2)])/2;});
    }
    for (int lag=0; lag<=10; ++lag)
        emit([&](int t){return -source[wrap(t-2)]*source[wrap(t+lag)];});
    observe(field);
}
}

int main(int argc, char** argv) {
    if (argc != 6) throw std::invalid_argument("chain frames warmup stride seed");
    int chain=std::stoi(argv[1]), frames=std::stoi(argv[2]);
    int warm=std::stoi(argv[3]), stride=std::stoi(argv[4]);
    if (chain<0 || frames<1 || warm<0 || stride<1) throw std::invalid_argument("invalid design");
    Random rng(std::stoull(argv[5])+1000003ULL*chain);
    boundary::Lattice lattice(side,period,true);
    auto field=lattice.initialize(rng,chain%2!=0);
    for (int i=0; i<warm; ++i) lattice.sweep(field,coupling,rng);
    std::cout<<std::setprecision(17);
    for (int frame=0; frame<frames; ++frame) {
        for (int i=0; i<stride; ++i) lattice.sweep(field,coupling,rng);
        std::cout<<chain<<','<<frame;
        three_slice(field);
    }
}
