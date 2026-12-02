// Six separate square orientations on every native spatial plane of the original chains.
#define YM_RADIAL_PROFILE_NO_MAIN
#include "radial_shell_wilson_profile.cpp"

using radial::Coord;
using radial::Grid;
using boundary::Field;

constexpr std::array<std::array<int,2>,6> planes{{{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}}};

class OrientedPlanes {
    Grid grid;
    int step;
    std::vector<Coord> positions, next;

public:
    OrientedPlanes(int length, int side) : grid(length), step(side), positions(grid.v), next(grid.plus) {
        for (int s=0;s<grid.v;++s) {
            positions[s]=grid.coords(s);
            if (step==2) for (int d=0;d<4;++d) next[s][d]=grid.plus[grid.plus[s][d]][d];
        }
    }

    std::vector<double> measure(const Field& field, bool check_paths=false) const {
        Field blocked;
        if (step==2) {
            blocked.resize(field.size());
            for (int s=0;s<grid.v;++s) for (int d=0;d<4;++d)
                blocked[4*s+d]=mul(field[4*s+d],field[4*grid.plus[s][d]+d]);
        }
        const Field& lines=step==1?field:blocked;
        std::vector<double> sums(4*planes.size()*grid.n);
        for (int s=0;s<grid.v;++s) for (int p=0;p<int(planes.size());++p) {
            auto [i,j]=planes[p];
            double energy=1-dot(mul(lines[4*s+i],lines[4*next[s][i]+j]),
                                mul(lines[4*s+j],lines[4*next[s][j]+i]));
            if (check_paths) {
                int at=s;
                Q direct=identity;
                for (auto [d,sign]:{std::pair<int,int>{i,1},{j,1},{i,-1},{j,-1}}) {
                    for (int k=0;k<step;++k) {
                        if (sign<0) at=grid.minus[at][d];
                        direct=mul(direct,sign<0?inverse(field[4*at+d]):field[4*at+d]);
                        if (sign>0) at=grid.plus[at][d];
                    }
                }
                if (at!=s || std::abs(energy-(1-direct[0]))>2e-14)
                    throw std::runtime_error("oriented native path check failed");
            }
            for (int d=0;d<4;++d) sums[(d*planes.size()+p)*grid.n+positions[s][d]]+=energy;
        }
        for (double& value:sums) value/=grid.n*grid.n*grid.n;
        return sums;
    }
};

int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--check") {
        Random random(481231);
        Grid grid(5);
        Field field(4*grid.v);
        for (Q& link:field) link=random.haar();
        for (int side:{1,2}) OrientedPlanes(grid.n,side).measure(field,true);
        return 0;
    }
    if (argc!=4) throw std::invalid_argument("length chain historic_warm_csv");
    int length=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    if ((length!=12 && length!=16 && length!=24) || chain<0 || chain>=12)
        throw std::invalid_argument("unknown original chain");
    int step=length==24?2:1;
    bool slow=chain%4>=2;
    int warm=step==1?(slow?768:512):(slow?1152:768), draws=step==1?192:128;
    double beta=step==1?2.299188:2.510363;
    std::uint64_t seed=633014278880917ULL+472193843ULL*length+92011793ULL*chain;
    Random random(seed);
    boundary::Lattice box(length,length,true);
    auto field=box.initialize(random,chain%2);
    OrientedPlanes detector(length,step);
    std::ifstream log(argv[3]);std::string line;
    if (!std::getline(log,line)) throw std::invalid_argument("missing archived warm log");
    for (int t=1;t<=warm;++t) {
        box.sweep(field,beta,random);
        if (t%128==0) {
            if (!std::getline(log,line)) throw std::runtime_error("short archived warm log");
            auto comma=line.find(',');double value=0.;
            for (double m:box.magnetic(field)) value+=m/length;
            if (std::stoi(line.substr(0,comma))!=t || std::abs(value-std::stod(line.substr(comma+1)))>3e-11)
                throw std::runtime_error("historic warm trajectory mismatch");
        }
    }
    for (int frame=0;frame<draws;++frame) {
        for (int k=0;k<4;++k) box.sweep(field,beta,random);
        const auto orientation=detector.measure(field);
        std::cout.write(reinterpret_cast<const char*>(orientation.data()),orientation.size()*sizeof(double));
    }
    if (!std::cout) throw std::runtime_error("incomplete oriented output");
}
