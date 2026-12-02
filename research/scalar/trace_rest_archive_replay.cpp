// Replay the original radial Wilson chains with full native spatial plane means.
#define YM_RADIAL_PROFILE_NO_MAIN
#include "radial_shell_wilson_profile.cpp"

using radial::Coord;
using radial::Grid;
using boundary::Field;

struct PlaneReading {
    std::vector<double> faces, original;
};

class PlaneObserver {
    const Grid grid;
    const int h;
    std::vector<Coord> positions, corners;

public:
    PlaneObserver(int length, int step) : grid(length), h(step),
        positions(grid.v), corners(grid.plus) {
        for (int site=0;site<grid.v;++site) {
            positions[site]=grid.coords(site);
            if (h==2) for (int d=0;d<4;++d) corners[site][d]=grid.plus[grid.plus[site][d]][d];
        }
    }

    PlaneReading measure(const Field& field, const std::array<Coord,2>& offsets) const {
        int n=grid.n/h, copies=h==1?1:2;
        Field blocked;
        if (h==2) {
            blocked.resize(field.size());
            for (int site=0;site<grid.v;++site) for (int d=0;d<4;++d)
                blocked[4*site+d]=mul(field[4*site+d],field[4*grid.plus[site][d]+d]);
        }
        const Field& lines=h==1?field:blocked;
        std::vector<double> sums(8*grid.n),checks(copies*2*n),original(copies*n);
        for (int site=0;site<grid.v;++site) {
            const auto& x=positions[site];
            std::array<double,4> electric{};
            double total=0.;
            for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
                double p=1-dot(mul(lines[4*site+i],lines[4*corners[site][i]+j]),
                               mul(lines[4*site+j],lines[4*corners[site][j]+i]));
                total+=p; electric[i]+=p; electric[j]+=p;
            }
            for (int d=0;d<4;++d) {
                sums[(2*d)*grid.n+x[d]]+=total-electric[d];
                sums[(2*d+1)*grid.n+x[d]]+=electric[d];
            }
            for (int copy=0;copy<copies;++copy) {
                const auto& o=offsets[copy];
                if (h==2 && ((x[0]&1)!=o[0] || (x[1]&1)!=o[1] || (x[2]&1)!=o[2] || (x[3]&1)!=o[3])) continue;
                int t=x[0]/h;
                checks[(2*copy)*n+t]+=total-electric[0];
                checks[(2*copy+1)*n+t]+=electric[0];
            }
        }
        for (double& s:sums) s/=3.*grid.n*grid.n*grid.n;
        for (double& s:checks) s/=3.*n*n*n;
        for (int copy=0;copy<copies;++copy) for (int t=0;t<n;++t)
            original[copy*n+t]=.5*checks[(2*copy+1)*n+t]
                      +.25*(checks[(2*copy)*n+t]+checks[(2*copy)*n+(t+1)%n]);
        return {std::move(sums),std::move(original)};
    }
};

void check_planes() {
    Random rng(20261202);
    Grid grid(6);
    Field field(4*grid.v);
    for (auto& u:field) u=rng.haar();
    for (int h:{1,2}) {
        std::array<Coord,2> offsets{};
        if (h==2) offsets={Coord{1,0,1,0},Coord{1,1,0,1}};
        auto read=PlaneObserver(grid.n,h).measure(field,offsets);
        std::vector<double> reference(8*grid.n);
        for (int s=0;s<grid.v;++s) for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
            int at=s;Q value=identity;
            for (auto [d,sign]:{std::pair<int,int>{i,1},{j,1},{i,-1},{j,-1}}) {
                for (int k=0;k<h;++k) {
                    if (sign<0) at=grid.minus[at][d];
                    value=mul(value,sign<0?inverse(field[4*at+d]):field[4*at+d]);
                    if (sign>0) at=grid.plus[at][d];
                }
            }
            if (at!=s) throw std::runtime_error("open path in check");
            for (int axis=0;axis<4;++axis) {
                int type=int(axis==i || axis==j);
                reference[(2*axis+type)*grid.n+grid.coords(s)[axis]]+=(1-value[0])/(3.*216);
            }
        }
        for (size_t k=0;k<reference.size();++k)
            if (std::abs(reference[k]-read.faces[k])>1e-13) throw std::runtime_error("native magnetic/electric check");
        int n=grid.n/h;
        for (int copy=0;copy<h;++copy) {
            auto original=radial::Observer(grid,h).mark<double>(field,offsets[copy]);
            for (int time=0;time<n;++time) {
                double mean=0.;for (int s=0;s<n*n*n;++s) mean+=original[2*n*n*n*n+time*n*n*n+s]/(n*n*n);
                if (std::abs(mean-read.original[copy*n+time])>1e-13) throw std::runtime_error("original cube check");
            }
        }
    }
    std::cout<<"Native magnetic/electric paths and historical subgrids agree.\n";
}

int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--check") { check_planes(); return 0; }
    if (argc!=4) throw std::invalid_argument("length chain archived_warm_csv");
    int length=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    if ((length!=12 && length!=16 && length!=24) || chain<0 || chain>=12)
        throw std::invalid_argument("unknown original chain");
    int h=length==24?2:1;
    bool slow=chain%4>=2;
    int warm=h==1?(slow?768:512):(slow?1152:768), draws=h==1?192:128;
    double beta=h==1?2.299188:2.510363;
    std::uint64_t seed=633014278880917ULL+472193843ULL*length+92011793ULL*chain;
    Random heat(seed),offset_rng(seed+648823716091ULL);
    boundary::Lattice box(length,length,true);
    auto field=box.initialize(heat,chain%2);
    PlaneObserver observer(length,h);
    std::ifstream log(argv[3]);std::string line;
    if (!std::getline(log,line)) throw std::invalid_argument("missing archive log");
    for (int t=1;t<=warm;++t) {
        box.sweep(field,beta,heat);
        if (t%128==0) {
            if (!std::getline(log,line)) throw std::runtime_error("short archive log");
            auto comma=line.find(',');double value=0.;
            for (double m:box.magnetic(field)) value+=m/length;
            if (std::stoi(line.substr(0,comma))!=t || std::abs(value-std::stod(line.substr(comma+1)))>3e-11)
                throw std::runtime_error("different trajectory at sweep "+std::to_string(t));
        }
    }
    for (int frame=0;frame<draws;++frame) {
        for (int k=0;k<4;++k) box.sweep(field,beta,heat);
        std::array<Coord,2> offsets{};
        if (h==2) {
            for (int d=0;d<4;++d) offsets[0][d]=int(h*offset_rng.uniform());
            offsets[1][0]=offsets[0][0];
            for (int d=1;d<4;++d) offsets[1][d]=int(h*offset_rng.uniform());
        }
        auto read=observer.measure(field,offsets);
        for (const auto* part:{&read.faces,&read.original})
            std::cout.write(reinterpret_cast<const char*>(part->data()),part->size()*sizeof(double));
    }
    if (!std::cout) throw std::runtime_error("incomplete plane output");
}
