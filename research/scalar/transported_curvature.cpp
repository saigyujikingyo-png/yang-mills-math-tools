// Equal-time SU(2) clovers joined by a straight spatial transporter.
#define main standard_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main

using Axes = std::array<int,3>;
using Fields = std::array<Q,3>;

class SpatialClovers {
    int L, volume;
    Axes strides;
    std::vector<std::array<std::array<Loop,4>,3>> paths;

    int neighbor(int x,int axis) const {
        const int step=strides[std::abs(axis)-1], coord=(x/step)%L;
        if (axis>0) return x+step*(coord==L-1 ? 1-L : 1);
        return x+step*(coord==0 ? L-1 : -1);
    }

    int link_label(int x,int axis) const {
        if (axis<0) return -link_label(neighbor(x,axis),-axis);
        return 4*x+axis+1;
    }

    static Q read(const std::vector<Q>& state,int offset,int label) {
        const auto& u=state[offset+std::abs(label)-1];
        return label>0 ? u : inverse(u);
    }

public:
    explicit SpatialClovers(int length) : L(length),volume(L*L*L),
        strides{1,L,L*L},paths(volume) {
        for (int x=0;x<volume;++x) {
            int plane=0;
            for (int i=1;i<=3;++i) for (int j=i+1;j<=3;++j,++plane) {
                const Loop around{i,j,-i,-j};
                for (int leaf=0;leaf<4;++leaf) {
                    int site=x;
                    for (int e=0;e<4;++e) {
                        const int axis=around[(leaf+e)%4];
                        paths[x][plane][leaf][e]=link_label(site,axis);
                        site=neighbor(site,axis);
                    }
                    if (site!=x) throw std::logic_error("Open clover leaf");
                }
            }
        }
    }

    std::vector<Fields> field(const std::vector<Q>& state,int time) const {
        const int offset=4*time*volume;
        std::vector<Fields> values(volume);
        for (int x=0;x<volume;++x) for (int p=0;p<3;++p) {
            for (const auto& e : paths[x][p]) {
                const Q q=mul(mul(read(state,offset,e[0]),read(state,offset,e[1])),
                              mul(read(state,offset,e[2]),read(state,offset,e[3])));
                for (int c=1;c<4;++c) values[x][p][c]+=q[c]*.25;
            }
        }
        return values;
    }

    std::array<double,2> measure(const std::vector<Q>& state,int time,int sign=1) const {
        const int offset=4*time*volume;
        const auto v=field(state,time);
        std::array<double,2> result{};
        for (int x=0;x<volume;++x) for (int k=1;k<=3;++k) {
            Q line=identity;
            int y=x;
            for (int d=0;d<2;++d) {
                line=mul(line,read(state,offset,link_label(y,sign*k)));
                y=neighbor(y,sign*k);
                for (int p=0;p<3;++p) {
                    const Q transported=mul(mul(line,v[y][p]),inverse(line));
                    result[d]+=dot(v[x][p],transported);
                }
            }
        }
        // The negative-direction sum equals the positive one after exchanging endpoints.
        for (double& value : result) value/=9*volume;
        return result;
    }

    void self_test() const {
        Random rng(37184269);
        std::vector<Q> state(4*volume,identity), rotated(state), gauge(volume);
        for (auto& g:gauge) g=rng.haar();
        for (int x=0;x<volume;++x) for (int k=1;k<=3;++k) state[4*x+k]=rng.haar();
        const auto reference=measure(state,0);
        double largest=0.;
        auto compare=[&](double value,double target) {
            if (!std::isfinite(value)) throw std::runtime_error("Nonfinite self-test value");
            largest=std::max(largest,std::abs(value-target));
            if (std::abs(value-target)>3e-12) throw std::runtime_error("Curvature self-test failed");
        };
        auto check_pair=[&](const std::array<double,2>& observed) {
            for (int d=0;d<2;++d) compare(observed[d],reference[d]);
        };
        check_pair(measure(state,0,-1));
        for (int x=0;x<volume;++x) for (int k=1;k<=3;++k) {
            rotated[4*x+k]=mul(mul(gauge[x],state[4*x+k]),inverse(gauge[neighbor(x,k)]));
        }
        const auto v=field(state,0), gv=field(rotated,0);
        for (int x=0;x<volume;++x) for (int p=0;p<3;++p) {
            const Q by_hand=mul(mul(gauge[x],v[x][p]),inverse(gauge[x]));
            for (int c=0;c<4;++c) compare(gv[x][p][c],by_hand[c]);
        }
        check_pair(measure(rotated,0));
        for (int mask=1;mask<8;++mask) {
            rotated=state;
            for (int x=0;x<volume;++x) for (int k=0;k<3;++k) {
                if ((mask&(1<<k)) && (x/strides[k])%L==L-1)
                    for (double& a:rotated[4*x+k+1]) a=-a;
            }
            check_pair(measure(rotated,0));
        }
        Axes axes{0,1,2};
        do {
            for (int mask=0;mask<8;++mask) {
                for (int x=0;x<volume;++x) {
                    int y=0;
                    for (int k=0;k<3;++k) {
                        int coord=(x/strides[k])%L;
                        if (mask&(1<<k)) coord=(L-coord)%L;
                        y+=coord*strides[axes[k]];
                    }
                    for (int k=0;k<3;++k) {
                        const int signed_axis=(mask&(1<<k) ? -1 : 1)*(axes[k]+1);
                        rotated[4*x+k+1]=read(state,0,link_label(y,signed_axis));
                    }
                }
                check_pair(measure(rotated,0));
            }
        } while (std::next_permutation(axes.begin(),axes.end()));
        const double wave=2*std::acos(-1.)/L;
        for (double amplitude:{.17,.0001}) {
            std::fill(state.begin(),state.end(),identity);
            auto angle=[&](int x) { return amplitude*std::sin(wave*x); };
            auto magnetic=[&](int x) {
                return .5*(std::sin(angle(x+1)-angle(x))+std::sin(angle(x)-angle(x-1)));
            };
            for (int x=0;x<volume;++x) {
                const double a=angle(x%L);
                state[4*x+2]={std::cos(a),0,0,std::sin(a)};
            }
            const auto result=measure(state,0);
            for (int d=1;d<=2;++d) {
                double exact=0.;
                for (int x=0;x<L;++x) exact+=magnetic(x)*(2*magnetic(x)+magnetic(x+d));
                compare(result[d-1],exact/(9*L));
                if (amplitude<.001) {
                    const double quadratic=std::pow(amplitude*std::sin(wave),2)*(2+std::cos(d*wave))/18.;
                    compare(result[d-1],quadratic);
                }
            }
        }
        std::cout<<std::setprecision(13)<<"48 cubic maps, 7 center twists, random local gauge, "
                 <<"opposite lines and two Abelian amplitudes passed; maximum absolute error "
                 <<largest<<'\n';
    }
};

int main(int argc,char** argv) {
    try {
        constexpr int length=6, buffer=2;
        constexpr double beta=2.299188;
        const SpatialClovers clovers(length);
        if (argc==2 && std::string(argv[1])=="--self-test") {
            clovers.self_test();
            return 0;
        }
        if (argc!=9) throw std::invalid_argument("Use gap seed cold|hot burn records stride inner chain");
        const int gap=std::stoi(argv[1]), burn=std::stoi(argv[4]), records=std::stoi(argv[5]);
        const int stride=std::stoi(argv[6]), inner=std::stoi(argv[7]), chain=std::stoi(argv[8]);
        const std::string start=argv[3];
        if ((gap!=2 && gap!=4) || (start!="hot" && start!="cold") || burn<0
            || records<1 || stride<1 || inner<1 || chain<0) throw std::invalid_argument("Invalid slab");
        const int width=2*buffer+gap, cut=buffer+gap/2, right=buffer+gap;
        Random rng(std::stoull(argv[2]));
        Slab box(length,width,0.,rng,start=="hot");
        std::vector<bool> middle(width,false), outer(width,false);
        middle[cut]=true;
        outer[buffer]=outer[right]=true;
        for (int i=0;i<burn;++i) box.sweep(beta,rng);
        std::cout<<std::setprecision(15)
                 <<"gap,chain,start,record,P,W,Z,O1,O2,left,right,side2,left_right\n";
        for (int record=0;record<records;++record) {
            for (int i=0;i<stride;++i) box.sweep(beta,rng);
            const auto base=box.matched_slices(2,true,&middle)[cut];
            const auto curvature=clovers.measure(box.snapshot(),cut);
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
                     <<','<<base[2]<<','<<curvature[0]<<','<<curvature[1]<<','<<left<<','<<other
                     <<','<<second<<','<<left*other<<'\n';
        }
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
    return 0;
}
