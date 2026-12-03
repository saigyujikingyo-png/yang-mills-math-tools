// Same Wilson action and positive half-source as the archived 50-column observer.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <deque>

namespace {
constexpr int side=4, volume=64, width=4;
constexpr double beta=2.299188;
using Row=std::array<double,12>;
using Features=std::array<double,3>;  // M, R, F in a single shear orientation
using Series=std::vector<std::array<Features,3>>;

class SlabMeasurement {
    int period;
    std::vector<std::array<int,4>> next;
    int wrap(int t) const { return (t+period)%period; }
public:
    explicit SlabMeasurement(int nt):period(nt),next(volume*nt) {
        if(nt<16 || nt%width) throw std::invalid_argument("incompatible cut geometry");
        for(int s=0;s<nt*volume;++s) for(int d=0;d<4;++d) {
            int stride=std::array<int,4>{volume,1,side,side*side}[d];
            int length=d?side:nt;
            next[s][d]=s+stride*((s/stride)%length==length-1?1-length:1);
        }
    }

    Series measure(const boundary::Field& field) const {
        Series out(period);
        std::vector<std::array<double,3>> electric(period),bond(period);
        for(int s=0;s<period*volume;++s) {
            int t=s/volume;
            double e[4]{},p[4][4]{},r[4][4]{};
            for(int j=1;j<=3;++j) {
                e[j]=dot(mul(field[4*s],field[4*next[s][0]+j]),
                         mul(field[4*s+j],field[4*next[s][j]]));
            }
            for(int i=1;i<=3;++i) for(int j=1;j<=3;++j) if(i!=j) {
                int right=next[s][i],up=next[s][j];
                Q a=mul(field[4*s+i],field[4*right+j]);
                Q b=mul(field[4*s+j],field[4*up+i]);
                p[i][j]=dot(a,b);
                r[i][j]=dot(mul(a,field[4*next[right][j]+j]),
                    mul(mul(field[4*s+j],field[4*up+j]),field[4*next[up][j]+i]));
            }
            for(int a=0;a<3;++a) {
                int i=a+1,j=(a+1)%3+1,k=(a+2)%3+1;
                out[t][a][0]+=(p[i][k]-p[j][k])/volume;
                out[t][a][1]+=(r[i][k]-r[j][k])/volume;
                electric[t][a]+=(e[i]-e[j])/volume;
            }
        }
        for(int t=0;t<period;++t) for(int a=0;a<3;++a)
            bond[t][a]=electric[t][a]+(out[t][a][0]+out[wrap(t+1)][a][0])/2;
        for(int t=0;t<period;++t) for(int a=0;a<3;++a)
            out[t][a][2]=bond[t][a]-bond[wrap(t+1)][a];
        return out;
    }

    // A source i steps to the left is -F(c-i-2); on the right it is F(c+j).
    Row products(const Series& means,int offset) const {
        Row row{};
        for(int c=offset;c<period;c+=width) for(int a=0;a<3;++a) {
            auto product=[&](int lag,int left,int right) {
                int i=lag/2,j=lag-i;
                auto arm=[&](int u,int v) {
                    double l=left==2 ? -means[wrap(c-u-2)][a][2] : means[wrap(c-u)][a][left];
                    return l*means[wrap(c+v)][a][right];
                };
                return (arm(i,j)+arm(j,i))/2;
            };
            for(int i=0;i<2;++i) for(int j=0;j<2;++j)
                row[2*j+i]+=(product(2+j,i,2)+product(2+j,2,i))/2;
            for(int lag=1;lag<=2;++lag) {
                int k=4+3*(lag-1);
                row[k]+=product(lag,0,0);
                row[k+1]+=(product(lag,0,1)+product(lag,1,0))/2;
                row[k+2]+=product(lag,1,1);
            }
            row[10]+=product(2,2,2);
            row[11]+=product(3,2,2);
        }
        for(double& value:row) value*=double(volume*width)/(3*period);
        return row;
    }

    std::array<Row,2> observe(const boundary::Field& outer,const boundary::Lattice& box,
                              uint64_t stream_key,int draws,bool audit) const {
        std::array<Row,2> rows{};
        auto initial=measure(outer);
        for(int offset=0;offset<width;++offset) {
            auto field=outer;
            auto means=initial;
            std::deque<Random> streams;
            for(int slab=0;slab<period/width;++slab) streams.emplace_back(stream_key+1000*offset+slab);
            for(int draw=1;draw<draws;++draw) {
                for(int slab=0;slab<period/width;++slab) {
                    for(int dt=0;dt<width;++dt) {
                        int t=wrap(offset+slab*width+dt);
                        for(int x=0;x<volume;++x) for(int d=0;d<4;++d)
                            if(dt || d==0) box.update_edge(field,4*(t*volume+x)+d,beta,streams[slab]);
                    }
                }
                auto values=measure(field);
                for(int t=0;t<period;++t) for(int a=0;a<3;++a) for(int j=0;j<3;++j)
                    means[t][a][j]+=values[t][a][j];
            }
            if(audit) {
                for(int c=offset;c<period;c+=width) for(int x=0;x<volume;++x) for(int dir=1;dir<=3;++dir)
                    if(field[4*(c*volume+x)+dir]!=outer[4*(c*volume+x)+dir])
                        throw std::logic_error("cut spatial link changed");
            }
            for(auto& orientations:means) for(auto& obs:orientations) for(double& y:obs) y/=draws;
            auto raw=products(initial,offset),improved=products(means,offset);
            for(size_t i=0;i<raw.size();++i) {
                rows[0][i]+=raw[i]/width;
                rows[1][i]+=improved[i]/width;
            }
        }
        return rows;
    }
};
}

int main(int argc,char** argv) {
    bool fixture=argc==2 && std::string(argv[1])=="--fixture";
    if(!fixture && argc!=8) throw std::invalid_argument("chain frames warmup stride draws outer_seed inner_seed");
    int id=fixture?1:std::stoi(argv[1]),frames=fixture?1:std::stoi(argv[2]);
    int warm=fixture?0:std::stoi(argv[3]),stride=fixture?1:std::stoi(argv[4]);
    int draws=fixture?2:std::stoi(argv[5]),period=fixture?32:224;
    if(id<0 || frames<1 || warm<0 || stride<1 || draws<1) throw std::invalid_argument("invalid chain");
    Random rng(fixture?39588597ULL:std::stoull(argv[6])+1000003ULL*id);
    uint64_t key=fixture?4237341ULL:std::stoull(argv[7]);
    boundary::Lattice box(side,period,true);
    SlabMeasurement measurement(period);
    auto field=box.initialize(rng,id%2!=0);
    for(int j=0;j<warm;++j) box.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int frame=0;frame<frames;++frame) {
        for(int j=0;j<stride;++j) box.sweep(field,beta,rng);
        auto rows=measurement.observe(field,box,key+1000000000ULL*id+100000ULL*frame,draws,fixture);
        std::cout<<id<<','<<frame;
        for(const auto& row:rows) for(double x:row) std::cout<<','<<x;
        std::cout<<'\n';
    }
}
