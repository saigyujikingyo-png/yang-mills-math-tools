// Frozen endpoint gauge alignment and one-colour exact marginal, no Monte Carlo updates.
#define main ym_alignment_existing_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main
#include <fstream>
#include <iomanip>
#include <random>

namespace seam_alignment {

constexpr int side=12, number=side*side*side, periods=6;
constexpr double coupling=2.299188;
using Spins=std::vector<Q>;
using Space=std::vector<std::array<Q,3>>;
using Matrix=std::array<Q,4>;

struct Site {
    std::array<int,3> next,prev;
    int parity;
};

std::vector<Site> lattice(){
    std::vector<Site> sites(number);
    for(int s=0;s<number;++s){
        int parity=0;
        for(int d=0,stride=1;d<3;++d,stride*=side){
            int c=s/stride%side;
            parity+=c;
            sites[s].next[d]=s+stride*(c+1==side?1-side:1);
            sites[s].prev[d]=s+stride*(c==0?side-1:-1);
        }
        sites[s].parity=parity%2;
    }
    return sites;
}

const auto sites=lattice();
double mag(const Q& q){return std::sqrt(dot(q,q));}
using V3=std::array<double,3>;
double inner(const V3& a,const V3& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V3 cross3(const V3& a,const V3& b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}

Q frame_quaternion(const V3& e1,const V3& e2){
    auto e3=cross3(e1,e2);
    const V3 col[3]={e1,e2,e3};
    const double tr=e1[0]+e2[1]+e3[2];
    Q q{};
    if(tr>0){
        q[0]=std::sqrt(1+tr)/2;
        for(int i=0;i<3;++i){int j=(i+1)%3,k=(i+2)%3;q[i+1]=(col[j][k]-col[k][j])/(4*q[0]);}
    }else{
        int i=e1[0]>e2[1]?0:1;
        if(col[2][2]>col[i][i])i=2;
        int j=(i+1)%3,k=(i+2)%3;
        q[i+1]=std::sqrt(1+col[i][i]-col[j][j]-col[k][k])/2;
        q[0]=(col[j][k]-col[k][j])/(4*q[i+1]);
        q[j+1]=(col[i][j]+col[j][i])/(4*q[i+1]);
        q[k+1]=(col[i][k]+col[k][i])/(4*q[i+1]);
    }
    return normalized(q);
}

int fallbacks=0;
Spins frames(const Space& u,Random& fallback){
    auto loop=[&](int i,int j){
        return mul(mul(u[0][i],u[sites[0].next[i]][j]),inverse(mul(u[0][j],u[sites[0].next[j]][i])));
    };
    Q a=loop(0,1),b=loop(0,2),root=identity;
    V3 v{a[1],a[2],a[3]},w{b[1],b[2],b[3]};
    double len=std::sqrt(inner(v,v));
    if(len>1e-12){
        for(double& t:v)t/=len;
        double projection=inner(v,w);
        for(int i=0;i<3;++i)w[i]-=projection*v[i];
        len=std::sqrt(inner(w,w));
        if(len>1e-12){for(double& t:w)t/=len;root=frame_quaternion(v,w);}
    }
    if(len<=1e-12){root=fallback.haar();++fallbacks;}
    Spins f(number);
    f[0]=root;
    for(int s=1;s<number;++s){
        int d=s%side?0:((s/side)%side?1:2);
        int p=sites[s].prev[d];
        f[s]=normalized(mul(inverse(u[p][d]),f[p]));
    }
    return f;
}

Spins relative(const Spins& a,const Spins& b){
    Spins out(number);
    for(int s=0;s<number;++s)out[s]=mul(a[s],inverse(b[s]));
    return out;
}

double logz(double field_squared){
    double y=coupling*coupling*field_squared/4, acc=1., term=1.;
    for(int k=1;k<100;++k){
        term*=y/(k*(k+1.));acc+=term;
        if(term<2e-17*acc)return std::log(acc);
    }
    throw std::runtime_error("no Bessel tail convergence");
}

void add_mv(Q& target,const Matrix& a,const Q& x){
    for(int row=0;row<4;++row)target[row]+=dot(a[row],x);
}

struct Graph {
    struct Bonds {std::array<Matrix,3> out,in;};
    std::vector<Bonds> bonds;
    Graph(const Space& lower,const Space& upper):bonds(number){
        for(int s=0;s<number;++s)for(int d=0;d<3;++d){
            int n=sites[s].next[d];const Q inv=inverse(upper[s][d]);
            for(int j=0;j<4;++j){
                Q e{};e[j]=1;
                Q col=mul(mul(lower[s][d],e),inv);
                for(int i=0;i<4;++i){bonds[s].out[d][i][j]=col[i];bonds[n].in[d][j][i]=col[i];}
            }
        }
    }
    Q staple(const Spins& spin,int s) const {
        Q q{};
        for(int d=0;d<3;++d){
            add_mv(q,bonds[s].out[d],spin[sites[s].next[d]]);
            add_mv(q,bonds[s].in[d],spin[sites[s].prev[d]]);
        }
        return q;
    }
    void ascend(Spins& spin,int count) const {
        for(int it=0;it<count;++it)for(int colour=0;colour<2;++colour){
            for(int s=0;s<number;++s)if(sites[s].parity==colour){
                Q q=staple(spin,s);
                double len=mag(q);
                if(len>1e-14){for(double& x:q)x/=len;spin[s]=q;}
            }
        }
    }
    // entries 0..2 are the full electric log weight, and both one-colour marginal log weights
    std::array<double,3> scores(const Spins& spin) const {
        std::array<double,3> sum{};std::array<double,2> electric{};
        for(int s=0;s<number;++s){
            Q q=staple(spin,s);int color=sites[s].parity;
            electric[color]+=dot(spin[s],q);
            sum[color+1]+=logz(dot(q,q));
        }
        if(std::abs(electric[0]-electric[1])>5e-8)throw std::runtime_error("colour incidence");
        sum[0]=coupling*electric[0];
        return sum;
    }
};

struct Layer {Space spatial;Spins time,frame;};
using Snapshot=std::array<Layer,periods>;

Snapshot read_field(const std::string& folder,int chain,int draw){
    std::string filename=folder+"/chain"+std::to_string(chain)+"_draw"+std::to_string(draw)+".f32";
    std::ifstream in(filename,std::ios::binary);if(!in)throw std::runtime_error(filename);
    Random fallback(824701+5231*chain+17*draw);
    Snapshot snap;
    for(auto& layer:snap){
        layer.spatial.resize(number);layer.time.resize(number);
        for(int s=0;s<number;++s)for(int d=0;d<4;++d){
            std::array<float,4> raw{};in.read(reinterpret_cast<char*>(raw.data()),sizeof(raw));
            Q q{raw[0],raw[1],raw[2],raw[3]};
            if(!in||std::abs(mag(q)-1)>2e-7)throw std::runtime_error("malformed snapshot");
            (d?layer.spatial[s][d-1]:layer.time[s])=normalized(q);
        }
        layer.frame=frames(layer.spatial,fallback);
    }
    if(in.peek()!=EOF)throw std::runtime_error("trailing snapshot data");
    return snap;
}

using Score=std::array<double,3>;
struct Row {std::string name; Score native,crossed;double matching;};
Score both(const Score& a,const Score& b){Score c{};for(int i=0;i<3;++i)c[i]=a[i]+b[i];return c;}

std::vector<Row> measure(const Layer& x1,const Layer& y1,const Layer& x2,const Layer& y2){
    Graph aa(x1.spatial,y1.spatial),bb(x2.spatial,y2.spatial),ab(x1.spatial,y2.spatial),ba(x2.spatial,y1.spatial);
    auto own=both(aa.scores(x1.time),bb.scores(x2.time));
    Graph upper(y1.spatial,y2.spatial);
    std::vector<Row> rows;
    auto emit=[&](const std::string& tag,const Spins& h1,const Spins& h2,double alignment){
        Spins crossed1(number),crossed2(number);
        for(int s=0;s<number;++s){
            crossed1[s]=mul(x1.time[s],h1[s]);crossed2[s]=mul(x2.time[s],h2[s]);
            if(std::abs(dot(x1.time[s],mul(crossed1[s],inverse(h1[s])))-1)>1e-9 ||
               std::abs(dot(x2.time[s],mul(crossed2[s],inverse(h2[s])))-1)>1e-9)
                throw std::runtime_error("terminal-map inverse");
        }
        rows.push_back({tag,own,both(ab.scores(crossed1),ba.scores(crossed2)),alignment});
    };
    Spins id(number,identity);
    emit("raw",id,id,upper.scores(id)[0]/(coupling*3*number));
    Spins h=relative(y1.frame,y2.frame);
    int previous=0;
    for(int n:{0,4,16,64}){
        upper.ascend(h,n-previous);previous=n;
        Spins rev=h;for(Q& v:rev)v=inverse(v);
        emit(n?"upper"+std::to_string(n):"tree",h,rev,upper.scores(h)[0]/(coupling*3*number));
    }
    auto saa=relative(x1.frame,y1.frame),sab=relative(x1.frame,y2.frame);
    auto sbb=relative(x2.frame,y2.frame),sba=relative(x2.frame,y1.frame);
    aa.ascend(saa,64);ab.ascend(sab,64);bb.ascend(sbb,64);ba.ascend(sba,64);
    Spins h1(number),h2(number);
    for(int s=0;s<number;++s){h1[s]=mul(inverse(saa[s]),sab[s]);h2[s]=mul(inverse(sbb[s]),sba[s]);}
    emit("pair64",h1,h2,(ab.scores(sab)[0]+ba.scores(sba)[0])/(coupling*6*number));
    return rows;
}

double electric_direct(const Layer& low,const Layer& high){
    double sum=0;
    for(int s=0;s<number;++s)for(int d=0;d<3;++d)
        sum+=dot(mul(low.time[s],high.spatial[s][d]),mul(low.spatial[s][d],low.time[sites[s].next[d]]));
    return sum;
}

void self_check(const std::string& folder){
    auto a=read_field(folder,0,16),b=read_field(folder,1,16);
    Graph forward(a[0].spatial, b[0].spatial), backward(b[0].spatial, a[0].spatial);
    Spins straight = relative(a[0].frame, b[0].frame);
    Spins reverse = relative(b[0].frame, a[0].frame);
    double reverse_error = 0.;
    for (int it = 0; it <= 64; ++it) {
        for (int s = 0; s < number; ++s) {
            const Q expected = inverse(straight[s]);
            for (int k = 0; k < 4; ++k)
                reverse_error = std::max(reverse_error, std::abs(reverse[s][k] - expected[k]));
        }
        if (it < 64) {
            forward.ascend(straight, 1);
            backward.ascend(reverse, 1);
        }
    }
    if (reverse_error > 2e-10) throw std::runtime_error("reversing both upper endpoints");
    auto raw=measure(a[5],a[0],b[5],b[0]);
    if(std::abs(raw[0].native[0]/coupling-electric_direct(a[5],a[0])-electric_direct(b[5],b[0]))>1e-8 ||
       std::abs(raw[0].crossed[0]/coupling-electric_direct(a[5],b[0])-electric_direct(b[5],a[0]))>1e-8)
        throw std::runtime_error("raw direct plaquette check");
    Random rng(27041053);
    auto gauge=[&](Layer& low,Layer& high){
        Spins gl(number),gh(number);
        for(int s=0;s<number;++s){gl[s]=rng.haar();gh[s]=rng.haar();}
        for(int s=0;s<number;++s){
            low.time[s]=mul(mul(gl[s],low.time[s]),inverse(gh[s]));
            for(int d=0;d<3;++d){int w=sites[s].next[d];
                low.spatial[s][d]=mul(mul(gl[s],low.spatial[s][d]),inverse(gl[w]));
                high.spatial[s][d]=mul(mul(gh[s],high.spatial[s][d]),inverse(gh[w]));
            }
        }
        low.frame=frames(low.spatial,rng);high.frame=frames(high.spatial,rng);
    };
    gauge(a[5],a[0]);gauge(b[5],b[0]);
    auto transformed=measure(a[5],a[0],b[5],b[0]);
    double worst=0;
    for(size_t i=1;i<raw.size();++i)for(int k=0;k<3;++k){
        worst=std::max(worst,std::abs(raw[i].native[k]-transformed[i].native[k]));
        worst=std::max(worst,std::abs(raw[i].crossed[k]-transformed[i].crossed[k]));
    }
    if(worst>2e-7)throw std::runtime_error("gauge covariance");
    for(double z:{.001,.2,3.,6*coupling}){
        if(std::abs(logz(z*z/(coupling*coupling))-std::log(2*std::cyl_bessel_i(1,z)/z))>2e-13)
            throw std::runtime_error("vMF Haar integral");
    }
    std::cout<<"inverse, upper-end swap, direct plaquette, both colours, vMF normalization and independent gauges passed; worst gauge log-score error "
             <<worst<<"; upper-end inversion error "<<reverse_error
             <<"; degenerate frames "<<fallbacks<<'\n';
}

void run(const std::string& folder){
    std::cout<<"chain1,chain2,draw,time,method,native_full,crossed_full,native_even,crossed_even,native_odd,crossed_odd,alignment\n";
    for(int c=0;c<8;c+=2)for(int draw:{16,48}){
        auto a=read_field(folder,c,draw),b=read_field(folder,c+1,draw);
        for(int t=0;t<periods;++t){
            for(auto& row:measure(a[t],a[(t+1)%periods],b[t],b[(t+1)%periods])){
                std::cout<<c<<','<<c+1<<','<<draw<<','<<t<<','<<row.name;
                for(int i=0;i<3;++i)std::cout<<','<<row.native[i]<<','<<row.crossed[i];
                std::cout<<','<<row.matching<<'\n';
            }
        }
    }
    std::cerr<<"degenerate root frames "<<fallbacks<<'\n';
}

Q plaquette(const Space& field, int site, int i, int j) {
    const Q path_ij = mul(field[site][i], field[sites[site].next[i]][j]);
    const Q path_ji = mul(field[site][j], field[sites[site].next[j]][i]);
    return mul(path_ij, inverse(path_ji));
}

double plaquette_mismatch_floor(const Space& first, const Space& second) {
    double total = 0.;
    for (int s = 0; s < number; ++s) {
        for (int i = 0; i < 3; ++i) {
            for (int j = i + 1; j < 3; ++j) {
                const Q p = plaquette(first, s, i, j);
                const Q q = plaquette(second, s, i, j);
                const double theta = std::acos(std::clamp(p[0], -1., 1.));
                const double psi = std::acos(std::clamp(q[0], -1., 1.));
                const double half_chord = std::sin((theta - psi) / 2);
                total += 4 * half_chord * half_chord;
            }
        }
    }
    return total / (32 * 3 * number);
}

void local_costs(const std::string& folder) {
    std::cout << "chain1,chain2,draw,time,method,positive_sum,negative_sum,"
                 "local_squares,positive_count,alignment_deficit,plaquette_floor\n";
    for (int c = 0; c < 8; c += 2) {
        for (int draw : {16, 48}) {
            const auto first = read_field(folder, c, draw);
            const auto second = read_field(folder, c + 1, draw);
            for (int t = 0; t < periods; ++t) {
                const auto& x1 = first[t];
                const auto& x2 = second[t];
                const auto& y1 = first[(t + 1) % periods];
                const auto& y2 = second[(t + 1) % periods];
                const auto floor = plaquette_mismatch_floor(y1.spatial, y2.spatial);
                Graph upper(y1.spatial, y2.spatial);
                for (int updates : {0, 64}) {
                    Spins h(number, identity);
                    if (updates) {
                        h = relative(y1.frame, y2.frame);
                        upper.ascend(h, updates);
                    }
                    const auto deficit = 1 - upper.scores(h)[0] / (coupling * 3 * number);
                    if (deficit + 1e-11 < floor)
                        throw std::runtime_error("spatial plaquette mismatch floor");
                    double pos = 0., neg = 0., squares = 0.;
                    int count = 0;
                    for (int s = 0; s < number; ++s) {
                        for (int d = 0; d < 3; ++d) {
                            const int w = sites[s].next[d];
                            auto transport = [&](const Q& q) {
                                return mul(mul(h[s], q), inverse(h[w]));
                            };
                            auto lower_in_upper = [&](const Layer& x) {
                                return mul(mul(inverse(x.time[s]), x.spatial[s][d]), x.time[w]);
                            };
                            Q lower_difference = lower_in_upper(x1);
                            Q upper_difference = y1.spatial[s][d];
                            const Q lower2 = transport(lower_in_upper(x2));
                            const Q upper2 = transport(y2.spatial[s][d]);
                            for (int k = 0; k < 4; ++k) {
                                lower_difference[k] -= lower2[k];
                                upper_difference[k] -= upper2[k];
                            }
                            const double cost = coupling * dot(lower_difference, upper_difference);
                            pos += std::max(cost, 0.);
                            neg += std::min(cost, 0.);
                            squares += cost * cost;
                            count += cost > 0.;
                        }
                    }
                    std::cout << c << ',' << c+1 << ',' << draw << ',' << t << ','
                              << (updates ? "upper64" : "raw") << ',' << pos << ','
                              << neg << ',' << squares << ',' << count << ','
                              << deficit << ',' << floor << '\n';
                }
            }
        }
    }
}

}

int main(int argc,char** argv){
    if(argc!=3)throw std::invalid_argument("check|measure|costs snapshot-folder");
    std::cout<<std::setprecision(16);
    if(std::string(argv[1])=="check")seam_alignment::self_check(argv[2]);
    else if(std::string(argv[1])=="measure")seam_alignment::run(argv[2]);
    else if(std::string(argv[1])=="costs")seam_alignment::local_costs(argv[2]);
    else throw std::invalid_argument("check, measure, or costs");
}
