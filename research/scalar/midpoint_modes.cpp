// Fourier intensities of the spatial plaquette field on a sampled middle slice.
#define main standard_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main

using Wave = std::array<int, 3>;

struct MagneticFace {
    std::array<int, 4> links;
    std::array<std::complex<double>, 9> phases;
};

class MagneticShells {
    int volume;
    std::vector<MagneticFace> faces;
public:
    explicit MagneticShells(int length) : volume(length*length*length) {
        // Representatives modulo n -> -n on the first and second cubic shells.
        const std::array<Wave, 9> momenta{{{1,0,0},{0,1,0},{0,0,1},
                                           {1,1,0},{1,-1,0},{1,0,1},{1,0,-1},{0,1,1},{0,1,-1}}};
        const double unit=-2*std::acos(-1.)/length;
        for (int site=0;site<volume;++site) {
            const Wave point{site%length,(site/length)%length,site/(length*length)};
            const Wave stride{1,length,length*length};
            auto next=[&](int axis) {
                return site+stride[axis]*(point[axis]==length-1 ? 1-length : 1);
            };
            for (int i=0;i<3;++i) for (int j=i+1;j<3;++j) {
                MagneticFace face{};
                face.links={4*site+i+1,4*next(i)+j+1,4*next(j)+i+1,4*site+j+1};
                for (std::size_t a=0;a<momenta.size();++a) {
                    const auto& n=momenta[a];
                    const double coordinate=n[0]*point[0]+n[1]*point[1]+n[2]*point[2]+.5*(n[i]+n[j]);
                    face.phases[a]=std::polar(1.,unit*coordinate);
                }
                faces.push_back(face);
            }
        }
    }

    std::array<double, 3> measure(const std::vector<Q>& state,int time) const {
        const int offset=4*time*volume;
        std::array<std::complex<double>, 9> waves{};
        double plaquette=0.;
        for (const auto& f:faces) {
            const auto& e=f.links;
            const double p=dot(mul(state[offset+e[0]],state[offset+e[1]]),
                               mul(state[offset+e[3]],state[offset+e[2]]));
            plaquette+=p;
            for (std::size_t a=0;a<waves.size();++a) waves[a]+=p*f.phases[a];
        }
        double first=0., second=0.;
        for (std::size_t a=0;a<waves.size();++a) (a<3 ? first : second)+=std::norm(waves[a]);
        return {plaquette/(3*volume),first/(27*volume),second/(54*volume)};
    }
};

void check_geometry() {
    constexpr int length=6, volume=length*length*length;
    auto index=[](const Wave& x) {
        int site=0;
        for (int i=2;i>=0;--i) site=site*length+(x[i]%length+length)%length;
        return site;
    };
    auto point=[](int site) { return Wave{site%length,(site/length)%length,site/(length*length)}; };
    Random random(53021995);
    std::vector<Q> state(4*volume), gauge(volume);
    for (auto& link:state) link=random.haar();
    for (auto& g:gauge) g=random.haar();
    MagneticShells shells(length);
    const auto expected=shells.measure(state,0);
    double error=0.;
    auto check=[&](const std::vector<Q>& transformed) {
        const auto result=shells.measure(transformed,0);
        for (std::size_t i=0;i<result.size();++i)
            error=std::max(error,std::abs(result[i]-expected[i]));
    };
    auto moved=state;
    for (int x=0;x<volume;++x) for (int i=0;i<3;++i) {
        Wave end=point(x);
        ++end[i];
        moved[4*x+i+1]=mul(mul(gauge[x],state[4*x+i+1]),inverse(gauge[index(end)]));
    }
    check(moved);
    for (int i=0;i<3;++i) {
        auto flipped=state;
        for (int x=0;x<volume;++x) if (point(x)[i]==3)
            for (double& v:flipped[4*x+i+1]) v=-v;
        check(flipped);
    }
    Wave axes{0,1,2};
    do {
        for (int mask=0;mask<8;++mask) {
            for (int x=0;x<volume;++x) {
                const Wave old=point(x);
                Wave image{1,2,3};
                for (int i=0;i<3;++i) image[axes[i]]+=((mask>>i)&1 ? -old[i] : old[i]);
                for (int i=0;i<3;++i) {
                    const bool reversed=(mask>>i)&1;
                    Wave start=image;
                    if (reversed) --start[axes[i]];
                    const Q& link=state[4*x+i+1];
                    moved[4*index(start)+axes[i]+1]=reversed ? inverse(link) : link;
                }
            }
            check(moved);
        }
    } while (std::next_permutation(axes.begin(),axes.end()));
    if (error>2e-13) throw std::runtime_error("Fourier shell symmetry check failed");
    std::cout<<std::setprecision(5)<<"Gauge, three centre sheets and 48 translated cubic actions: "
             <<error<<" maximum absolute drift\n";
}

int main(int argc,char** argv) {
    try {
        if (argc==2 && std::string(argv[1])=="--check") {check_geometry(); return 0;}
        if (argc!=9) throw std::invalid_argument("Use gap seed cold|hot burn records stride inner chain");
        const int gap=std::stoi(argv[1]), burn=std::stoi(argv[4]), records=std::stoi(argv[5]);
        const int stride=std::stoi(argv[6]), inner=std::stoi(argv[7]), chain=std::stoi(argv[8]);
        const std::string start=argv[3];
        if ((gap!=2 && gap!=4) || (start!="cold" && start!="hot") || burn<0 || records<1
            || stride<1 || inner<1) throw std::invalid_argument("Invalid open-slab settings");
        const int length=6, buffer=2, width=2*buffer+gap, cut=buffer+gap/2, right=buffer+gap;
        constexpr double beta=2.299188;
        Random rng(std::stoull(argv[2]));
        Slab box(length,width,0.,rng,start=="hot");
        MagneticShells shells(length);
        std::vector<bool> middle(width,false), outer(width,false);
        middle[cut]=true;
        outer[buffer]=outer[right]=true;
        for (int i=0;i<burn;++i) box.sweep(beta,rng);
        std::cout<<std::setprecision(13)
                 <<"gap,chain,start,record,P,W,Z,I1,I2,left,right,side2,left_right\n";
        for (int record=0;record<records;++record) {
            for (int i=0;i<stride;++i) box.sweep(beta,rng);
            const auto base=box.matched_slices(2,true,&middle)[cut];
            const auto modes=shells.measure(box.snapshot(),cut);
            if (std::abs(base[0]-modes[0])>8e-13)
                throw std::runtime_error("Independent plaquette sum differs from the Wilson observable");
            double left=0., other=0., second=0.;
            for (int i=0;i<inner;++i) {
                box.sweep(beta,rng,cut,width+1);
                const auto values=box.matched_slices(2,true,&outer);
                const double l=values[buffer][1], r=values[right][1];
                left+=l/inner;
                other+=r/inner;
                second+=(l*l+r*r)/(2*inner);
            }
            std::cout<<gap<<','<<chain<<','<<start<<','<<record<<','<<base[0]<<','<<base[1]
                     <<','<<base[2]<<','<<modes[1]<<','<<modes[2]<<','<<left<<','<<other
                     <<','<<second<<','<<left*other<<'\n';
        }
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
