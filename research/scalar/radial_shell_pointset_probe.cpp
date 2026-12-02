// Ordinary periodic Wilson roots and independent interior heatbaths with one fixed shell.
#define YM_RADIAL_PROFILE_NO_MAIN
#include "radial_shell_wilson_profile.cpp"

namespace pointset {
using boundary::Field;
using boundary::Lattice;
using radial::Coord;
using radial::Grid;
constexpr int side=12, roots=96, forks=8;
constexpr double beta=2.299188;
constexpr std::array<int,3> radii{2,3,4}, depths{1,4,12};

struct Source {
    radial::Paths paths;
    std::array<int,32> edges;
    explicit Source(const Grid& grid) {
        for(int e=0;e<32;++e) {
            Coord site{};
            for(int j=0;j<4;++j) site[j]=(paths.vertex[e]>>j)&1;
            edges[e]=4*grid.index(site)+paths.axis[e];
        }
    }
    std::array<double,2> operator()(const Field& field) const {
        radial::Paths::Local raw, smooth;
        for(int e=0;e<32;++e) raw[e]=field[edges[e]];
        paths.smooth(raw,smooth);
        return {paths.energy(smooth),paths.energy(raw)};
    }
};

struct Shell {
    int radius;
    std::vector<int> interior;
    std::vector<int> region;
    std::array<int,3> count{};
    Shell(const Grid& grid,int r):radius(r),region(4*grid.v) {
        for(int site=0;site<grid.v;++site) {
            Coord x=grid.coords(site);
            for(int d=0;d<4;++d) {
                int distance2=0;
                for(int j=0;j<4;++j) {
                    // Twice the midpoint displacement from (1/2,1/2,1/2,1/2).
                    int a=2*x[j]+(d==j)-1;
                    a=(a+3*grid.n)%(2*grid.n)-grid.n;
                    distance2+=a*a;
                }
                int e=4*site+d;
                region[e]=distance2<4*r*r?0:(distance2<4*(r+1)*(r+1)?1:2);
                ++count[region[e]];
                if(region[e]==0) interior.push_back(e);
            }
        }
    }
    void sweep(const Lattice& lattice,Field& f,double coupling,Random& rng) const {
        if(coupling==0) {
            for(int e:interior) f[e]=rng.haar();
        } else {
            for(int e:interior) lattice.update_edge(f,e,coupling,rng);
        }
    }
    int crossings(const Grid& grid) const {
        int crosses=0;
        for(int s=0;s<grid.v;++s) for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
            std::array<int,4> face{region[4*s+i],region[4*grid.plus[s][i]+j],
                                   region[4*s+j],region[4*grid.plus[s][j]+i]};
            auto range=std::minmax_element(face.begin(),face.end());
            crosses+=*range.first==0 && *range.second==2;
        }
        return crosses;
    }
};

std::uint64_t root_seed(int chain) {
    return 5607302180411ULL+1000000007ULL*chain;
}
std::uint64_t fork_seed(int chain,int root,int ri,int fork) {
    std::uint64_t z=1000000000000000ULL+(((chain*roots+root)*3+ri)*forks+fork);
    z+=0x9e3779b97f4a7c15ULL;
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}

void check() {
    Grid grid(side);
    Lattice lattice(side,side,true);
    Source source(grid);
    Random rng(13651840779ULL);
    Field field=lattice.initialize(rng,true),other=lattice.initialize(rng,true),transformed(field);
    std::vector<Q> gauge(grid.v);
    for(Q& a:gauge) a=rng.haar();
    for(int site=0;site<grid.v;++site) for(int d=0;d<4;++d)
        transformed[4*site+d]=mul(mul(gauge[site],field[4*site+d]),inverse(gauge[grid.plus[site][d]]));
    double error=0;
    auto ref=source(field),gref=source(transformed);
    auto original=radial::Observer(grid,1).mark<double>(field,{});
    error=std::max({std::abs(ref[0]-original[0]),std::abs(ref[1]-original[2*grid.v]),
                    std::abs(ref[0]-gref[0]),std::abs(ref[1]-gref[1])});
    for(int r:radii) {
        Shell shell(grid,r);
        for(int e:source.edges) if(shell.region[e]) throw std::logic_error("source crosses inner boundary");
        int crossings=shell.crossings(grid);
        if(crossings) throw std::logic_error("plaquette crossing the complete shell");
        for(int e:shell.interior) {
            int site=e/4,d=e%4;
            Q s=mul(mul(gauge[site],lattice.edge_staple(field,e)),inverse(gauge[grid.plus[site][d]]));
            Q actual=lattice.edge_staple(transformed,e);
            for(int i=0;i<4;++i) error=std::max(error,std::abs(s[i]-actual[i]));
        }
        Field a=field,b=other;
        Random ra(10808142),rb(10808142);
        shell.sweep(lattice,a,0,ra);
        shell.sweep(lattice,b,0,rb);
        for(size_t e=0;e<a.size();++e) {
            if(shell.region[e]==0 && a[e]!=b[e]) throw std::logic_error("Haar refresh depends on root");
            if(shell.region[e]!=0 && (a[e]!=field[e]||b[e]!=other[e])) throw std::logic_error("Haar moved fixed edge");
        }
        if(source(a)!=source(b)) throw std::logic_error("Haar inner fields mismatch");
        for(int k=0;k<depths.back();++k) shell.sweep(lattice,a,beta,ra);
        for(size_t e=0;e<a.size();++e) if(shell.region[e]!=0 && a[e]!=field[e])
            throw std::logic_error("Wilson branch moved fixed edge");
        std::cout<<"r "<<r<<" inside "<<shell.count[0]<<" shell "<<shell.count[1]
                 <<" outside "<<shell.count[2]<<" crossing "<<crossings<<" fixed_and_Haar_exact 1\n";
    }
    std::cout<<std::setprecision(15)<<"max_gauge_and_profile_error "<<error<<"\n";
    if(error>2e-12) throw std::logic_error("gauge or profile mismatch");
}

double spatial_mean(const Lattice& lattice,const Field& f) {
    auto layers=lattice.magnetic(f);
    double total=0;
    for(double p:layers) total+=p;
    return total/layers.size();
}

void run(int chain,bool bench) {
    if(chain<0||chain>=12) throw std::invalid_argument("chain must be 0 through 11");
    Grid grid(side);
    Lattice lattice(side,side,true);
    Source source(grid);
    const std::array<Shell,3> shell{Shell(grid,2),Shell(grid,3),Shell(grid,4)};
    Random bulk(root_seed(chain));
    Field field=lattice.initialize(bulk,chain%2);
    int warm=bench?6:(chain%4<2?512:768);
    int records=bench?2:roots;
    std::cerr<<"sweep,spatial_plaquette\n"<<std::setprecision(15);
    for(int t=1;t<=warm;++t) {
        lattice.sweep(field,beta,bulk);
        if(t%128==0) std::cerr<<t<<','<<spatial_mean(lattice,field)<<'\n';
    }
    std::cout<<"chain,root,radius,branch,depth,F1,raw,root_F1,root_raw,spatial\n"<<std::setprecision(16);
    for(int root=0;root<records;++root) {
        for(int i=0;i<4;++i) lattice.sweep(field,beta,bulk);
        auto root_observation=source(field);
        double magnetic=spatial_mean(lattice,field);
        Field clone=field;
        for(int ri=0;ri<3;++ri) {
            const Shell& cut=shell[ri];
            for(int branch=0;branch<forks;++branch) {
                Random rng(fork_seed(chain,root,ri,branch));
                for(int e:cut.interior) clone[e]=field[e];
                int done=0;
                for(int k:depths) {
                    while(done<k) { cut.sweep(lattice,clone,beta,rng); ++done; }
                    auto obs=source(clone);
                    std::cout<<chain<<','<<root<<','<<cut.radius<<','<<branch<<','<<k<<','
                             <<obs[0]<<','<<obs[1]<<','<<root_observation[0]<<','
                             <<root_observation[1]<<','<<magnetic<<'\n';
                }
            }
        }
        if(!std::cout) throw std::runtime_error("incomplete data stream");
    }
}
}

int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="check") pointset::check();
    else if(argc==3&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"))
        pointset::run(std::stoi(argv[2]),std::string(argv[1])=="bench");
    else throw std::invalid_argument("check, run CHAIN, or bench CHAIN");
}
