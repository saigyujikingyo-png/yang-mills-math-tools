// Joint spatial tests on a true color of central SU(2) Wilson links.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <iomanip>

namespace {
constexpr double beta = 2.299188;
using Triple = std::array<double, 3>;
struct Data { double y, d, divergence, response; };

struct Box {
    int side, period, volume;
    std::vector<boundary::Neighbor> sites;
    Box(int l, int t): side(l), period(t), volume(l*l*l), sites(t*volume) {
        const int strides[] = {volume, 1, side, side*side};
        for (int s=0; s<period*volume; ++s) for (int d=0; d<4; ++d) {
            int stride=strides[d], extent=d==0?period:side, x=s/stride%extent;
            sites[s].plus[d]=s+stride*(x+1==extent?1-extent:1);
            sites[s].minus[d]=s+stride*(x==0?extent-1:-1);
        }
    }

    void observe(const boundary::Field& field) const {
        std::vector<Triple> response(period), scores(volume);
        std::vector<double> electric(period), magnetic(period), bond(period), source(period);
        std::array<double,6> costs{};
        std::vector<Data> data(volume);
        for (int t=0; t<period; ++t) {
            int offset=t*volume;
            for (int x=0; x<volume; ++x) {
                int s=offset+x;
                const Q& u=field[4*s+3];
                Q magnetic_sum[2]{}, force{}, difference{};
                for (int j=0; j<3; ++j) {
                    int back=sites[s].minus[j];
                    Q front=mul(mul(field[4*s+j],field[4*sites[s].plus[j]+3]),inverse(field[4*sites[s].plus[3]+j]));
                    Q rear=mul(mul(inverse(field[4*back+j]),field[4*back+3]),field[4*sites[back].plus[3]+j]);
                    for (int a=0; a<4; ++a) {
                        force[a]+=beta*(front[a]+rear[a]);
                        if (j==0) difference[a]=front[a]-rear[a];
                        else magnetic_sum[j-1][a]=front[a]+rear[a];
                    }
                    if (j>0) {
                        double sign=j==1?1.:-1.;
                        magnetic[t]+=sign*dot(u,front)/volume;
                        electric[t]+=sign*dot(mul(field[4*s],field[4*sites[s].plus[0]+j]),
                                               mul(field[4*s+j],field[4*sites[s].plus[j]]))/volume;
                    }
                }
                Q g{};
                for (int a=0; a<4; ++a) g[a]=magnetic_sum[0][a]-magnetic_sum[1][a];
                double p=dot(u,g);
                data[x]={p/4,(dot(magnetic_sum[0],magnetic_sum[0])-dot(magnetic_sum[1],magnetic_sum[1]))/4,
                         3*p-dot(g,force)+p*dot(u,force),beta*(dot(g,difference)-p*dot(u,difference))};
            }
            for (int x=0; x<volume; ++x) {
                const auto& left=data[sites[offset+x].minus[3]-offset];
                const auto& right=data[sites[offset+x].plus[3]-offset];
                Triple multiplier={1.,(left.d*left.y+right.d*right.y)/2,left.y*right.y};
                for (int a=0; a<3; ++a) {
                    response[t][a]+=multiplier[a]*data[x].response/(2*volume);
                    scores[x][a]=multiplier[a]*data[x].divergence;
                }
            }
            for (int x=0; x<volume; ++x) {
                const auto& h=scores[x];
                const auto& neighbor=scores[sites[offset+x].plus[3]-offset];
                int k=0;
                for (int a=0; a<3; ++a) for (int b=a; b<3; ++b) {
                    costs[k++]+=(h[a]*h[b]+h[a]*neighbor[b]+neighbor[a]*h[b])/(2*volume*period);
                }
            }
        }
        for (int t=0; t<period; ++t) bond[t]=electric[t]+(magnetic[t]+magnetic[(t+1)%period])/2;
        for (int t=0; t<period; ++t) source[t]=bond[t]-bond[(t+1)%period];
        for (int j : {1,5,9}) {
            double norm=0;
            Triple J{};
            for (int t=0; t<period; ++t) {
                norm-=volume*source[(t+period-2)%period]*source[(t+2*j)%period]/period;
                double legs=source[(t+j)%period]+source[(t+period-j-2)%period];
                for (int a=0; a<3; ++a) J[a]+=volume*response[t][a]*legs/(2*period);
            }
            std::cout<<','<<norm;
            for (double z:J) std::cout<<','<<z;
        }
        for (double z:costs) std::cout<<','<<z;
        std::cout<<'\n';
    }
};
}

int main(int argc,char** argv) {
    bool fixture=argc==2 && std::string(argv[1])=="--fixture";
    if (!fixture && argc!=8) throw std::invalid_argument("L period chain frames warmup stride seed");
    int l=fixture?4:std::stoi(argv[1]), t=fixture?32:std::stoi(argv[2]);
    int chain=fixture?1:std::stoi(argv[3]), n=fixture?1:std::stoi(argv[4]);
    int warm=fixture?0:std::stoi(argv[5]), stride=fixture?1:std::stoi(argv[6]);
    if (l<4 || l%2 || t<24 || chain<0 || n<1 || warm<0 || stride<1)
        throw std::invalid_argument("incompatible geometry or chain");
    Random rng(fixture?40517633ULL:std::stoull(argv[7])+1000000007ULL*l+1000003ULL*chain);
    boundary::Lattice lattice(l,t,true);
    Box observer(l,t);
    auto field=lattice.initialize(rng,chain%2!=0);
    for (int s=0; s<warm; ++s) lattice.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for (int frame=0; frame<n; ++frame) {
        for (int s=0; s<stride; ++s) lattice.sweep(field,beta,rng);
        if (fixture) std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(Q));
        std::cout<<chain<<','<<frame;
        observer.observe(field);
    }
}
