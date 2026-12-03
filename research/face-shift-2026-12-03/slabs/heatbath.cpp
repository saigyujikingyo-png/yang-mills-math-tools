// Pure SU(2) Wilson lattice with periodic space. The slab sampler fixes spatial
// end faces. The periodic-time mode measures scalar correlation differences.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Q = std::array<double, 4>;
using Loop = std::array<int, 4>;
constexpr Q identity{1, 0, 0, 0};

Q mul(const Q& a, const Q& b) {
    return {a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],
            a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]+a[2]*b[0]+a[3]*b[1]-a[1]*b[3],
            a[0]*b[3]+a[3]*b[0]+a[1]*b[2]-a[2]*b[1]};
}
Q inverse(Q a) { return {a[0], -a[1], -a[2], -a[3]}; }
double dot(const Q& a, const Q& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}
Q normalized(Q a) {
    const double length = std::sqrt(dot(a,a));
    for (double& x : a) x /= length;
    return a;
}

class Random {
    std::mt19937_64 engine;
    std::normal_distribution<double> normal;
public:
    explicit Random(std::uint64_t seed) : engine(seed) {}
    explicit Random(const Random&) = delete;
    double uniform() { return std::generate_canonical<double,53>(engine); }
    Q haar() { return normalized({normal(engine),normal(engine),normal(engine),normal(engine)}); }
    // The density of w=1-q0 is proportional to e^(-kw) sqrt(w(2-w)).
    Q central(double k) {
        if (k < 1) {
            for (;;) {
                Q q = haar();
                if (uniform() < std::exp(k*(q[0]-1))) return q;
            }
        }
        double w;
        for (;;) {
            const double n = normal(engine);
            w = (-std::log1p(-uniform()) + 0.5*n*n) / k;
            const double u = uniform();
            if (w < 2 && u*u < 1 - w/2) break;
        }
        double x, y, r;
        do {
            x = 2*uniform()-1; y = 2*uniform()-1; r = x*x+y*y;
        } while (r >= 1);
        const double transverse = std::sqrt(w*(2-w));
        const double scale = 2 * transverse * std::sqrt(1-r);
        return {1-w, scale*x, scale*y, transverse*(1-2*r)};
    }
};

struct Link {
    Q value = identity;
    std::array<std::array<int,3>,6> paths{};
    int count = 0;
};
struct Face { Loop loop; int t, mu, nu; };
using FourierSlice=std::array<std::complex<double>,8>;

class Slab {
    int L, T, volume;
    std::vector<Link> links;
    std::vector<int> dynamic;
    std::vector<Face> faces;
    std::vector<int> probe;
    int label(int t, int x, int mu) const { return 1 + 4*(t*volume+x)+mu; }
    int shifted(int x, int mu) const {
        const int stride = mu==1 ? 1 : (mu==2 ? L : L*L);
        return x+((x/stride)%L==L-1 ? 1-L : 1)*stride;
    }
    Q read(int e) const {
        const Q& v = links[std::abs(e)-1].value;
        return e>0 ? v : inverse(v);
    }
    static Q signed_link(const std::vector<Q>& state,int e) {
        const Q& u=state[std::abs(e)-1];
        return e>0 ? u : inverse(u);
    }
    std::vector<double> spatial_plaquettes(const std::vector<Q>& state,
                                            const std::vector<bool>* times=nullptr) const {
        std::vector<double> out(T,0.);
        for (const auto& f:faces) if (f.mu!=0 && f.t<T && (!times || (*times)[f.t])) {
            const auto& w=f.loop;
            const Q q=mul(mul(signed_link(state,w[0]),signed_link(state,w[1])),
                          mul(signed_link(state,w[2]),signed_link(state,w[3])));
            out[f.t]+=q[0]/(3*volume);
        }
        return out;
    }
    void spatial_smear(std::vector<Q>& state,double old_weight,const std::vector<bool>* times=nullptr) const {
        auto next=state;
        for (int i:dynamic) if (i%4!=0 && (!times || (*times)[i/(4*volume)])) {
            Q h=state[i];
            for (auto& v:h) v*=old_weight;
            for (const auto& path:links[i].paths) {
                if ((std::abs(path[0])-1)%4==0) continue;
                const Q s=mul(mul(signed_link(state,path[0]),signed_link(state,path[1])),
                              signed_link(state,path[2]));
                for (int a=0;a<4;++a) h[a]+=s[a];
            }
            if (dot(h,h)>1e-26) next[i]=normalized(h);
        }
        state.swap(next);
    }
    void add_face(Loop loop, int t, int mu, int nu) {
        const int index = static_cast<int>(faces.size());
        faces.push_back({loop,t,mu,nu});
        if ((mu==0 && (t==T/2-1 || t==T/2)) || (mu!=0 && t==T/2)) probe.push_back(index);
        for (int i=0;i<4;++i) {
            auto& edge = links[std::abs(loop[i])-1];
            if (edge.count == 6) throw std::runtime_error("Duplicate incident face");
            int a=loop[(i+1)%4], b=loop[(i+2)%4], c=loop[(i+3)%4];
            // Re(q r)=q·inverse(r); Re(inverse(q) r)=q·r.
            edge.paths[edge.count++] = loop[i]>0 ? std::array<int,3>{-c,-b,-a}
                                                  : std::array<int,3>{a,b,c};
        }
    }
    Q staple(int i) const {
        Q total{};
        for (const auto& path : links[i].paths) {
            Q s=mul(mul(read(path[0]),read(path[1])),read(path[2]));
            for (int k=0;k<4;++k) total[k]+=s[k];
        }
        return total;
    }
    double deficit(const Loop& f) const {
        const Q q=mul(mul(read(f[0]),read(f[1])),mul(read(f[2]),read(f[3])));
        return 1-q[0];
    }

public:
    // A copy of the links, in time/site/direction order, for slice measurements.
    std::vector<Q> snapshot() const {
        std::vector<Q> state(links.size());
        for (std::size_t i=0;i<links.size();++i) state[i]=links[i].value;
        return state;
    }
    void restore_snapshot(const std::vector<Q>& state) {
        if (state.size()!=links.size()) throw std::invalid_argument("incorrect snapshot geometry");
        for (const Q& q:state)
            if (!std::isfinite(dot(q,q)) || std::abs(dot(q,q)-1)>2e-6)
                throw std::invalid_argument("invalid unit quaternion in snapshot");
        for (std::size_t i=0;i<links.size();++i) links[i].value=normalized(state[i]);
    }
    Slab(int size, int time, double phi, Random& random, bool hot, bool periodic=false)
        : L(size), T(time), volume(L*L*L), links(4*(periodic ? T : T+1)*volume) {
        const int slices=periodic ? T : T+1;
        for (int t=0;t<slices;++t) for (int x=0;x<volume;++x) {
            for (int mu=0;mu<4;++mu) {
                const int i=label(t,x,mu)-1;
                const bool active = periodic || (mu==0 ? t<T : t>0 && t<T);
                if (active) dynamic.push_back(i);
                const double angle = mu==1 ? (double(t)/T)*phi/L : 0.;
                links[i].value = hot && active ? random.haar() : Q{std::cos(angle),0,0,std::sin(angle)};
            }
            for (int mu=0;mu<4;++mu) for (int nu=mu+1;nu<4;++nu) {
                if (mu==0 && t==T) continue;
                const int next_t=periodic ? (t+(mu==0))%T : t+(mu==0);
                const int next_x=mu==0 ? x : shifted(x,mu);
                add_face({label(t,x,mu),label(next_t,next_x,nu),
                          -label(t,shifted(x,nu),mu),-label(t,x,nu)},t,mu,nu);
            }
        }
        if (int(dynamic.size()) != volume*(4*T-(periodic ? 0 : 3)) || int(probe.size())!=9*volume)
            throw std::runtime_error("Incorrect slab geometry");
        for (int i : dynamic)
            if (links[i].count!=6) throw std::runtime_error("Missing dynamic staple");
    }
    void sweep(double beta, Random& random, int frozen_offset=-1, int width=4) {
        for (int i : dynamic) {
            if (frozen_offset>=0 && i%4!=0 && (i/(4*volume))%width==frozen_offset) continue;
            Q h=staple(i);
            const double r=std::sqrt(dot(h,h));
            if (r < 1e-14) { links[i].value=random.haar(); continue; }
            for (double& v:h) v/=r;
            links[i].value=mul(h,random.central(beta*r));
        }
    }
    double action() const {
        double total=0;
        for (const auto& f:faces) total+=deficit(f.loop);
        return total;
    }
    // First the six-orientation scalar, then the three electric components
    // and the mean over the magnetic components.
    std::array<double,5> center() const {
        std::array<double,5> o{};
        for (int j:probe) {
            const Face& f=faces[j];
            if (f.mu==0) o[f.nu] += deficit(f.loop)/(2*volume);
            else o[4] += deficit(f.loop)/(3*volume);
        }
        o[0]=(o[1]+o[2]+o[3]+3*o[4])/6;
        return o;
    }
    // Average of spatial plaquettes on every time slice, before and after
    // two simultaneous spatial APE steps (one-half old link, one-half staples).
    std::vector<std::array<double,2>> magnetic_slices() const {
        auto state=snapshot();
        const auto raw=spatial_plaquettes(state);
        spatial_smear(state,4.);
        spatial_smear(state,4.);
        const auto smooth=spatial_plaquettes(state);
        std::vector<std::array<double,2>> result(T);
        for (int t=0;t<T;++t) result[t]={raw[t],smooth[t]};
        return result;
    }
    // Fixed physical square and a neutral pair of parallel spatial winding lines.
    // jump[x][i] is x+b*i and the line products are anchored at their first site.
    std::vector<std::array<double,3>> matched_slices(int b,bool smear=true,
                                                     const std::vector<bool>* times=nullptr) const {
        if (b<1 || L%b || 2*b>=L) throw std::invalid_argument("The lines require b dividing L and 2b<L");
        if (times && int(times->size())!=T)
            throw std::invalid_argument("Slice selection needs one mask entry per measured time");
        auto state=snapshot();
        const auto local=spatial_plaquettes(state,times);
        const int steps=(b*b+3)/4;
        if (smear) {
            const double alpha=double(b*b)/(8*steps);
            for (int j=0;j<steps;++j) spatial_smear(state,4*(1-alpha)/alpha,times);
        }
        std::vector<std::array<int,3>> jump(volume);
        for (int x=0;x<volume;++x) for (int i=0;i<3;++i) {
            int y=x;
            for (int k=0;k<b;++k) y=shifted(y,i+1);
            jump[x][i]=y;
        }
        const std::array<int,3> stride{1,L,L*L};
        std::vector<std::array<Q,3>> lines(volume);
        std::vector<std::array<double,3>> winding(volume);
        std::vector<std::array<double,3>> result(T);
        for (int t=0;t<T;++t) {
            if (times && !(*times)[t]) continue;
            for (int x=0;x<volume;++x) for (int i=0;i<3;++i) {
                int y=x;
                Q u=identity;
                for (int k=0;k<b;++k) {
                    u=mul(u,state[label(t,y,i+1)-1]);
                    y=shifted(y,i+1);
                }
                lines[x][i]=u;
            }
            double squares=0., pairs=0.;
            for (int x=0;x<volume;++x) for (int i=0;i<3;++i) {
                for (int j=i+1;j<3;++j) {
                    const Q ij=mul(lines[x][i],lines[jump[x][i]][j]);
                    const Q ji=mul(lines[x][j],lines[jump[x][j]][i]);
                    squares+=dot(ij,ji);
                }
                if ((x/stride[i])%L==0) {
                    Q u=identity;
                    int y=x;
                    for (int k=0;k<L;k+=b) {u=mul(u,lines[y][i]); y=jump[y][i];}
                    winding[x][i]=u[0];
                }
            }
            for (int x=0;x<volume;++x) for (int i=0;i<3;++i) if ((x/stride[i])%L==0) {
                for (int j=0;j<3;++j) if (j!=i)
                    pairs+=winding[x][i]*winding[jump[x][j]][i];
            }
            result[t]={local[t],squares/(3*volume),pairs/(6*L*L)};
        }
        return result;
    }
    // Site-centred Wilson densities at the three lowest axial momenta.
    // Distribute a face equally to its four vertices before taking the transform.
    std::vector<FourierSlice> momentum_slices() const {
        using Complex=std::complex<double>;
        if (links.size()!=static_cast<std::size_t>(4*T*volume))
            throw std::invalid_argument("The momentum estimator requires periodic time");
        std::vector<Complex> phase(L);
        const double unit_angle=2*std::acos(-1.)/L;
        for (int x=0;x<L;++x) phase[x]=std::polar(1.,unit_angle*x);
        const Complex vertex_factor=(1.+phase[1])/2.;
        const std::array<int,3> stride{1,L,L*L};
        std::vector<FourierSlice> out(T);
        for (const auto& f:faces) {
            const int origin=((f.loop[0]-1)/4)%volume;
            const bool electric=f.mu==0;
            const double value=deficit(f.loop)/(6*volume)*(electric ? .5 : 1.);
            out[f.t][6]+=value;
            out[f.t][7]+=electric ? value : -value;
            if (electric) {
                out[(f.t+1)%T][6]+=value;
                out[(f.t+1)%T][7]+=value;
            }
            for (int a=0;a<3;++a) {
                Complex amp=value*phase[(origin/stride[a])%L];
                if (f.mu==a+1 || f.nu==a+1) amp*=vertex_factor;
                out[f.t][2*a]+=amp;
                out[f.t][2*a+1]+=electric ? amp : -amp;
                if (electric) {
                    out[(f.t+1)%T][2*a]+=amp;
                    out[(f.t+1)%T][2*a+1]+=amp;
                }
            }
        }
        return out;
    }
    // Both copies start from the identical outer sample. At any finite update
    // depth their difference estimates a lower bound on the true bridge variance.
    std::array<double,18> bridge_pairs(int b,int half_width,int offset,int depth,
                                       double beta,Random& left_rng,Random& right_rng,
                                       const std::array<double,3>& center) {
        const int width=2*half_width;
        if (half_width<1 || T%width || offset<0 || offset>=width || depth<1 ||
            links.size()!=static_cast<std::size_t>(4*T*volume))
            throw std::invalid_argument("Invalid periodic bridge");
        const auto original=snapshot();
        auto restore=[&] {
            for (std::size_t i=0;i<original.size();++i) links[i].value=original[i];
        };
        using Slices=std::vector<std::array<double,3>>;
        auto observe=[&] {
            const auto slices=matched_slices(b);
            Slices midpoints;
            for (int t=(offset+half_width)%width;t<T;t+=width) midpoints.push_back(slices[t]);
            return midpoints;
        };
        auto evolve=[&](Random& rng) {
            sweep(beta,rng,offset,width);
            const auto first=observe();
            for (int j=1;j<depth;++j) sweep(beta,rng,offset,width);
            return std::array<Slices,2>{first,depth==1 ? first : observe()};
        };
        const auto a=evolve(left_rng);
        restore();
        const auto c=evolve(right_rng);
        restore();
        std::array<double,18> out{};
        const double weight=.5/a[0].size();
        for (std::size_t t=0;t<a[0].size();++t) {
            int slot=0;
            for (int i=0;i<3;++i) for (int j=i;j<3;++j,++slot) {
                out[slot]+=weight*((a[1][t][i]-center[i])*(a[1][t][j]-center[j])+
                                    (c[1][t][i]-center[i])*(c[1][t][j]-center[j]));
                for (int d=0;d<2;++d)
                    out[6+6*d+slot]+=weight*(a[d][t][i]-c[d][t][i])*(a[d][t][j]-c[d][t][j]);
            }
        }
        return out;
    }
    void rotate_periodic(Random& rng) {
        std::vector<Q> sites(T*volume);
        for (auto& u:sites) u=rng.haar();
        for (int t=0;t<T;++t) for (int x=0;x<volume;++x) for (int mu=0;mu<4;++mu) {
            const int target=mu==0 ? (t+1)%T*volume+x : t*volume+shifted(x,mu);
            auto& u=links[label(t,x,mu)-1].value;
            u=mul(mul(sites[t*volume+x],u),inverse(sites[target]));
        }
    }
    // The three wall normals have independent offsets. Averaging their cross
    // products over all offsets leaves only the spatial zero mode in common.
    std::vector<double> wall_differences(int spacing,int step) const {
        if (spacing<1 || L%spacing || step<1 || T%(2*step) ||
            links.size()!=static_cast<std::size_t>(4*T*volume))
            throw std::invalid_argument("Wall offsets require divisible periodic geometry");
        const std::array<int,3> strides{1,L,L*L};
        std::vector<std::vector<double>> residue(T,std::vector<double>(3*spacing));
        for (const auto& f:faces) if (f.mu!=0) {
            const int i=5-f.mu-f.nu; // Zero-based axis normal to the face.
            const int origin=((f.loop[0]-1)/4)%volume;
            const int h=(origin/strides[i])%spacing;
            residue[f.t][i*spacing+h]+=(1-deficit(f.loop))*spacing/volume;
        }
        std::vector<double> full(T);
        for (int t=0;t<T;++t) for (int i=0;i<3;++i) {
            double mean=0.;
            for (int h=0;h<spacing;++h) mean+=residue[t][i*spacing+h]/spacing;
            full[t]+=mean/3;
            for (int h=0;h<spacing;++h) residue[t][i*spacing+h]-=mean;
        }
        std::vector<double> result(T/step+1);
        for (double p:full) result[0]+=p/T;
        for (int n=0;n<T/(2*step);++n) for (int t=0;t<T;++t) {
            const int u=(t+n*step)%T,v=(u+step)%T;
            result[1+2*n]+=(full[t]-result[0])*(full[u]-full[v])/T;
            for (int j=0;j<3*spacing;++j)
                result[2+2*n]+=residue[t][j]*(residue[u][j]-residue[v][j])/(9*spacing*T);
        }
        return result;
    }
    void verify_local_action(Random& random) {
        for (unsigned j=0;j<23;++j) {
            const int i=dynamic[(j*137)%dynamic.size()];
            const double before=action();
            const Q old=links[i].value, h=staple(i), next=random.haar();
            links[i].value=next;
            const double error=std::abs(action()-before-(dot(old,h)-dot(next,h)));
            if (error>2e-9) throw std::runtime_error("Local heat-bath action mismatch");
        }
    }
    void verify_twist_seam(double phi) {
        const double before=action(), central=center()[0];
        auto gauge=[&](int t,int x) {
            double a=(double(t)/T)*(x%L)*phi/L;
            return Q{std::cos(a),0.,0.,std::sin(a)};
        };
        for(int t=0;t<=T;++t) for(int x=0;x<volume;++x) for(int mu=0;mu<4;++mu) {
            if(t==T && mu==0) continue;
            const Q a=gauge(t,x), b=mu==0 ? gauge(t+1,x) : gauge(t,shifted(x,mu));
            auto& u=links[label(t,x,mu)-1].value;
            u=mul(mul(a,u),inverse(b));
            if(t==T && mu==1) {
                const double angle=x%L==L-1 ? phi : 0;
                if(std::abs(u[0]-std::cos(angle))+std::abs(u[3]-std::sin(angle))>1e-12)
                    throw std::runtime_error("Boundary seam mismatch");
            }
        }
        if(std::abs(before-action())>2e-9 || std::abs(central-center()[0])>1e-12)
            throw std::runtime_error("Gauge-invariant response mismatch");
    }
};

constexpr int lags=5;
using Measurements=std::array<double,2+3*lags>;

Measurements time_differences(const std::vector<std::array<double,2>>& magnetic) {
    const int count=static_cast<int>(magnetic.size());
    Measurements values{};
    for (const auto& p:magnetic)
        for (int i=0;i<2;++i) values[i]+=p[i]/count;
    for (int n=0;n<lags;++n) {
        for (int t=0;t<count;++t) {
            const auto& p=magnetic[t];
            const auto& a=magnetic[(t+n)%count];
            const auto& b=magnetic[(t+n+1)%count];
            int slot=2+3*n;
            for (int i=0;i<2;++i) for (int j=i;j<2;++j) {
                values[slot++]+=((p[i]-values[i])*(a[j]-b[j])+
                                 (p[j]-values[j])*(a[i]-b[i]))/(2*count);
            }
        }
    }
    return values;
}

Measurements across_frozen_slices(const std::vector<std::array<double,2>>& means, int offset,
                                  const std::array<double,2>& center) {
    const int T=static_cast<int>(means.size());
    std::array<std::array<double,3>,lags+1> moments{};
    Measurements out{};
    for (const auto& obs:means) for (int i=0;i<2;++i) out[i]+=obs[i]/T;
    for (int cut=offset;cut<T;cut+=4) for (int n=0;n<=lags;++n) {
        for (int left:{n/2,(n+1)/2}) {
            const auto& a=means[(cut-left+T)%T];
            const auto& b=means[(cut+n-left)%T];
            int pair=0;
            for (int i=0;i<2;++i) for (int j=i;j<2;++j)
                moments[n][pair++]+=((a[i]-center[i])*(b[j]-center[j])+
                                      (a[j]-center[j])*(b[i]-center[i]))/T;
        }
    }
    // T/4 cuts, two placements and two operator permutations give total weight T.
    for (int n=0;n<lags;++n) for (int pair=0;pair<3;++pair)
        out[2+3*n+pair]=moments[n][pair]-moments[n+1][pair];
    return out;
}

Measurements conditional_measurement(Slab& box, double beta, Random& rng, int T,
                                     int offset, int inner) {
    std::vector<std::array<double,2>> means(T);
    for (int i=0;i<inner;++i) {
        box.sweep(beta,rng,offset);
        const auto obs=box.magnetic_slices();
        for (int t=0;t<T;++t) for (int j=0;j<2;++j) means[t][j]+=obs[t][j]/inner;
    }
    // Fixed offsets from an independent pilot. Translation invariance cancels
    // either constant in the expected time difference.
    return across_frozen_slices(means,offset,{.6704,.96525});
}

using ThreeScalars=std::array<double,3>;

std::vector<double> matched_differences(const std::vector<ThreeScalars>& means, int b,
                                        int offset, const ThreeScalars& center) {
    const int T=static_cast<int>(means.size()), width=2*b, midpoint=T/(2*b);
    std::vector<std::array<double,6>> moments(midpoint+1);
    std::vector<double> out(3+6*midpoint);
    for (const auto& value:means) for (int i=0;i<3;++i) out[i]+=value[i]/T;
    for (int n=0;n<=midpoint;++n) {
        int used=0;
        for (int t=0;t<T;++t) {
            const int s=(t+n*b)%T;
            const int first=(T+t-offset)%T, second=(T+s-offset)%T;
            if (offset>=0 && first%width && second%width && first/width==second/width) continue;
            ++used;
            int k=0;
            for (int i=0;i<3;++i) for (int j=i;j<3;++j)
                moments[n][k++]+=(means[t][i]-center[i])*(means[s][j]-center[j])+
                                 (means[t][j]-center[j])*(means[s][i]-center[i]);
        }
        if (!used) throw std::runtime_error("No eligible conditional time pair");
        for (double& v:moments[n]) v/=2*used;
    }
    for (int n=0;n<midpoint;++n) for (int k=0;k<6;++k) out[3+6*n+k]=moments[n][k]-moments[n+1][k];
    return out;
}

std::vector<double> momentum_products(const std::vector<FourierSlice>& means,int b,int offset,
                                      bool zero_calibration=false,bool balanced=false,double center=.4) {
    const int T=static_cast<int>(means.size()), width=2*b, midpoint=T/width;
    std::vector<double> result(3*midpoint);
    std::vector<std::array<double,3>> zero(midpoint);
    for (int n=1;n<=midpoint;++n) {
        int used=0, zero_used=0;
        for (int t=0;t<T;++t) {
            const int s=(t+n*b)%T;
            const int first=(T+t-offset)%T, second=(T+s-offset)%T;
            // An insertion on a cut touches two independent integration slabs.
            if (offset>=0 && (first%width==0 || second%width==0 || first/width==second/width)) continue;
            if (zero_calibration && (!balanced || offset<0 || first%b!=0)) {
                // Omitting the cut and its midpoint gives equal symmetrized endpoint
                // marginals at all lags, so every fixed shift cancels on each sample.
                const double a=means[t][6].real()-center, u=means[t][7].real();
                const double c=means[s][6].real()-center, v=means[s][7].real();
                auto& m=zero[n-1];
                m[0]+=a*c;
                m[1]+=.5*(u*c+a*v);
                m[2]+=u*v;
                ++zero_used;
            }
            for (int a=0;a<3;++a) {
                const auto& x=means[t];
                const auto& y=means[s];
                const int j=2*a, k=3*(n-1);
                result[k]+=std::real(x[j]*std::conj(y[j]));
                result[k+1]+=.5*std::real(x[j]*std::conj(y[j+1])+x[j+1]*std::conj(y[j]));
                result[k+2]+=std::real(x[j+1]*std::conj(y[j+1]));
                ++used;
            }
        }
        if (!used) throw std::runtime_error("No separated support at this momentum lag");
        for (int k=0;k<3;++k) result[3*(n-1)+k]/=used;
        if (zero_calibration) {
            if (!zero_used) throw std::runtime_error("No eligible zero-momentum pair");
            for (double& v:zero[n-1]) v/=zero_used;
        }
    }
    if (zero_calibration) for (int j=0;j<midpoint-1;++j)
        for (int k=0;k<3;++k) result.push_back(zero[j][k]-zero[j+1][k]);
    return result;
}

std::vector<double> momentum_measurement(Slab& box,int T,int b,int offset,int inner,double beta,
                                         Random& rng,bool zero_calibration,bool balanced) {
    if (!inner) return momentum_products(box.momentum_slices(),b,-1,zero_calibration,balanced);
    std::vector<FourierSlice> means(T);
    for (int j=0;j<inner;++j) {
        box.sweep(beta,rng,offset,2*b);
        const auto obs=box.momentum_slices();
        for (int t=0;t<T;++t) for (std::size_t k=0;k<obs[t].size();++k) means[t][k]+=obs[t][k]/double(inner);
    }
    return momentum_products(means,b,offset,zero_calibration,balanced);
}

int matched_chain(int argc,char** argv) {
    const bool balanced=std::string(argv[1])=="--balanced-ward";
    const bool zero_calibration=balanced || std::string(argv[1])=="--ward-pair";
    const bool momentum=zero_calibration || std::string(argv[1])=="--momentum";
    if (argc!=(momentum ? 13 : 16))
        throw std::invalid_argument("Use --matched, --momentum, --ward-pair or --balanced-ward L T b beta seed cold|hot burn blocks batch stride inner; append meanP meanW meanZ for --matched");
    const int L=std::stoi(argv[2]), T=std::stoi(argv[3]), b=std::stoi(argv[4]);
    const double beta=std::stod(argv[5]);
    const std::string start=argv[7];
    const int burn=std::stoi(argv[8]), blocks=std::stoi(argv[9]), batch=std::stoi(argv[10]);
    const int stride=std::stoi(argv[11]),inner=std::stoi(argv[12]);
    const ThreeScalars center=momentum ? ThreeScalars{} :
        ThreeScalars{std::stod(argv[13]),std::stod(argv[14]),std::stod(argv[15])};
    if (momentum && b<2) throw std::invalid_argument("Momentum insertions require b >= 2");
    if (b<1 || L>64 || L<=2*b || L%b || T<8*b || T>256 || T%(2*b) ||
        !std::isfinite(beta) || beta<0 || (start!="cold" && start!="hot") ||
        burn<0 || blocks<1 || batch<1 || stride<1 || batch%stride || inner<0 ||
        !std::all_of(center.begin(),center.end(),[](double x){return std::isfinite(x);}))
        throw std::invalid_argument("Invalid physical block geometry or sampling parameters");
    Random rng(std::stoull(argv[6]));
    Slab box(L,T,0.,rng,start=="hot",true);
    for (int i=0;i<burn;++i) box.sweep(beta,rng);
    const int midpoint=T/(2*b);
    std::cout<<std::setprecision(15)<<"block";
    if (momentum) {
        for (int n=1;n<=midpoint;++n) for (const char* pair:{"aa","au","uu"}) std::cout<<",c"<<n<<pair;
        if (zero_calibration) for (int n=1;n<midpoint;++n)
            for (const char* pair:{"aa","au","uu"}) std::cout<<",z"<<n<<pair;
    } else {
        std::cout<<",p,w,z";
        for (int n=0;n<midpoint;++n) for (const char* pair:{"pp","pw","pz","ww","wz","zz"})
            std::cout<<",d"<<n<<pair;
    }
    std::cout<<'\n';
    int measurement=0;
    for (int block=0;block<blocks;++block) {
        std::vector<double> total(momentum ? 3*midpoint+(zero_calibration ? 3*(midpoint-1) : 0) : 3+6*midpoint);
        for (int sweep=1;sweep<=batch;++sweep) {
            box.sweep(beta,rng);
            if (sweep%stride) continue;
            int offset=inner ? measurement%(2*b) : -1;
            if (momentum) {
                const auto values=momentum_measurement(box,T,b,offset,inner,beta,rng,zero_calibration,balanced);
                for (std::size_t i=0;i<total.size();++i) total[i]+=values[i];
                ++measurement;
                continue;
            }
            std::vector<ThreeScalars> means(T);
            if (inner) {
                for (int j=0;j<inner;++j) {
                    box.sweep(beta,rng,offset,2*b);
                    auto obs=box.matched_slices(b);
                    for (int t=0;t<T;++t) for (int i=0;i<3;++i) means[t][i]+=obs[t][i]/inner;
                }
            } else means=box.matched_slices(b);
            auto values=matched_differences(means,b,offset,center);
            for (std::size_t k=0;k<total.size();++k) total[k]+=values[k];
            ++measurement;
        }
        std::cout<<block;
        for (double v:total) std::cout<<','<<v/(batch/stride);
        std::cout<<'\n';
    }
    return 0;
}

int filter_chain(int argc,char** argv) {
    if (argc!=16)
        throw std::invalid_argument("Use --filter L T b beta seed cold|hot burn blocks batch stride inner meanP meanW meanZ");
    const int L=std::stoi(argv[2]), T=std::stoi(argv[3]), b=std::stoi(argv[4]);
    const double beta=std::stod(argv[5]);
    const std::string start=argv[7];
    const int burn=std::stoi(argv[8]),blocks=std::stoi(argv[9]),batch=std::stoi(argv[10]),
              stride=std::stoi(argv[11]),inner=std::stoi(argv[12]);
    const ThreeScalars center{std::stod(argv[13]),std::stod(argv[14]),std::stod(argv[15])};
    if (b<1 || 2*b>=L || L>64 || L%b || T<8*b || T>256 || T%(2*b) ||
        !std::isfinite(beta) || beta<0 || (start!="hot" && start!="cold") ||
        burn<0 || blocks<1 || batch<1 || stride<1 || batch%stride || inner<1 ||
        !std::all_of(center.begin(),center.end(),[](double x){return std::isfinite(x);}))
        throw std::invalid_argument("Invalid reflected Wilson filter");
    Random rng(std::stoull(argv[6]));
    Slab box(L,T,0.,rng,start=="hot",true);
    for (int j=0;j<burn;++j) box.sweep(beta,rng);
    const int half=T/2, levels=half/b;
    std::cout<<std::setprecision(15)<<"block";
    for (int k=0;k<levels;++k) for (const char* field:{"pw","ww","zw","uww"})
        std::cout<<','<<field<<k;
    std::cout<<'\n';
    int sample=0;
    for (int block=0;block<blocks;++block) {
        std::vector<double> total(4*levels);
        for (int j=1;j<=batch;++j) {
            box.sweep(beta,rng);
            if (j%stride) continue;
            const int cut=sample++%half;
            std::vector<bool> times(T);
            for (int t=cut%b;t<T;t+=b) times[t]=true;
            std::vector<ThreeScalars> avg(T);
            for (int a=0;a<inner;++a) {
                box.sweep(beta,rng,cut,half);
                const auto obs=box.matched_slices(b,true,&times);
                for (int t=cut%b;t<T;t+=b) for (int i=0;i<3;++i) avg[t][i]+=obs[t][i]/inner;
            }
            for (int origin:{cut,cut+half}) for (int k=0;k<levels;++k) {
                const int delta=k*b;
                const double fwd=avg[(origin+delta)%T][1]-avg[(origin+delta+b)%T][1];
                const double rev=avg[(origin-delta+T)%T][1]-avg[(origin-delta-b+T)%T][1];
                for (int i=0;i<3;++i)
                    total[4*k+i]+=.25*(avg[origin][i]-center[i])*(fwd+rev);
                total[4*k+3]+=.5*fwd*rev;
            }
        }
        std::cout<<block;
        for (double value:total) std::cout<<','<<value/(batch/stride);
        std::cout<<'\n';
    }
    return 0;
}

int open_gram_chain(int argc,char** argv) {
    const bool witness=std::string(argv[1])=="--open-witness";
    if (argc!=(witness ? 20 : 14))
        throw std::invalid_argument("Use --open-gram L b buffer gap beta seed cold|hot burn blocks batch stride inner");
    const int L=std::stoi(argv[2]), b=std::stoi(argv[3]), buffer=std::stoi(argv[4]), gap=std::stoi(argv[5]);
    const double beta=std::stod(argv[6]);
    const auto seed=std::stoull(argv[7]);
    const std::string start=argv[8];
    const int burn=std::stoi(argv[9]), blocks=std::stoi(argv[10]), batch=std::stoi(argv[11]);
    const int stride=std::stoi(argv[12]), inner=std::stoi(argv[13]);
    if (L<3 || L>64 || b<1 || b>31 || L%b || 2*b>=L || buffer<1 || buffer>128 ||
        gap<0 || gap>256 || !std::isfinite(beta) || beta<0 || (start!="cold" && start!="hot") ||
        burn<0 || blocks<1 || batch<1 || stride<1 || batch%stride || inner<0)
        throw std::invalid_argument("Invalid open time slab");
    const bool midpoint=std::string(argv[1])=="--open-midpoint";
    ThreeScalars reference{},coefficients{};
    if (witness) for (int i=0;i<3;++i) {
        reference[i]=std::stod(argv[14+i]);
        coefficients[i]=std::stod(argv[17+i]);
        if (!std::isfinite(reference[i]) || !std::isfinite(coefficients[i]))
            throw std::invalid_argument("Use finite witness coefficients");
    }
    if (midpoint && (gap==0 || gap%2))
        throw std::invalid_argument("The reflected midpoint requires a positive even gap.");
    const int T=2*buffer+gap, right_time=buffer+gap, cut=buffer+gap/2;
    Random rng(seed);
    Slab box(L,T,0.,rng,start=="hot");
    std::vector<bool> times(T,false);
    times[buffer]=times[right_time]=true;
    const auto endpoint_times=times;
    if (midpoint) times[cut]=true;
    for (int i=0;i<burn;++i) box.sweep(beta,rng);
    std::cout<<std::setprecision(15)<<"block,lp,lw,lz,rp,rw,rz,pp,pw,pz,ww,wz,zz,direct_lw,direct_rw,direct_ww";
    if (midpoint) {
        std::cout<<",mp,mw,mz,side_pp,side_pw,side_pz,side_ww,side_wz,side_zz";
        std::cout<<",mid_pp,mid_pw,mid_pz,mid_ww,mid_wz,mid_zz";
        std::cout<<",cross_pp,cross_pw,cross_pz,cross_wp,cross_ww,cross_wz,cross_zp,cross_zw,cross_zz";
    }
    if (witness) std::cout<<",linear,linear2,exponential,exponential2";
    std::cout<<'\n';
    for (int block=0;block<blocks;++block) {
        std::vector<double> totals(midpoint ? 39 : witness ? 19 : 15,0.);
        auto add_witness=[&](const ThreeScalars& observed,double weight) {
            double score=0.;
            for (int i=0;i<3;++i) score+=coefficients[i]*(observed[i]-reference[i]);
            const double linear=1.+score, exponential=std::exp(std::clamp(score,-3.,3.));
            totals[15]+=weight*linear; totals[16]+=weight*linear*linear;
            totals[17]+=weight*exponential; totals[18]+=weight*exponential*exponential;
        };
        for (int step=0;step<batch;++step) {
            box.sweep(beta,rng);
            if ((step+1)%stride) continue;
            const auto raw=box.matched_slices(b,true,&times);
            ThreeScalars left=raw[buffer],right=raw[right_time];
            totals[12]+=left[1]; totals[13]+=right[1]; totals[14]+=left[1]*right[1];
            if (witness && (gap==0 || inner==0)) {
                add_witness(left,.5); add_witness(right,.5);
            }
            if (midpoint) {
                const auto& middle=raw[cut];
                for (int i=0;i<3;++i) totals[15+i]+=middle[i];
                int ix=0;
                for (int i=0;i<3;++i) for (int j=i;j<3;++j,++ix) {
                    if (!inner) totals[18+ix]+=(left[i]*left[j]+right[i]*right[j])/2;
                    totals[24+ix]+=middle[i]*middle[j];
                }
            }
            if (gap>0 && inner>0) {
                left={}; right={};
                for (int j=0;j<inner;++j) {
                    // Only this interior spatial slice is frozen. The two time intervals
                    // are independent conditional on it, including for an odd gap.
                    box.sweep(beta,rng,cut,T+1);
                    const auto observed=box.matched_slices(b,true,&endpoint_times);
                    for (int i=0;i<3;++i) {
                        left[i]+=observed[buffer][i]/inner;
                        right[i]+=observed[right_time][i]/inner;
                    }
                    if (witness) {
                        add_witness(observed[buffer],.5/inner);
                        add_witness(observed[right_time],.5/inner);
                    }
                    if (midpoint) {
                        int ix=0;
                        const auto& a=observed[buffer];
                        const auto& c=observed[right_time];
                        for (int i=0;i<3;++i) for (int j=i;j<3;++j,++ix)
                            totals[18+ix]+=(a[i]*a[j]+c[i]*c[j])/(2*inner);
                    }
                }
            }
            for (int i=0;i<3;++i) {
                totals[i]+=left[i]; totals[3+i]+=right[i];
                if (midpoint) for (int j=0;j<3;++j)
                    totals[30+3*i+j]+=(left[i]+right[i])*raw[cut][j]/2;
            }
            int pos=6;
            for (int i=0;i<3;++i) for (int j=i;j<3;++j)
                totals[pos++]+=(left[i]*right[j]+left[j]*right[i])/2;
        }
        std::cout<<block;
        for (double value:totals) std::cout<<','<<value/(batch/stride);
        std::cout<<'\n';
    }
    return 0;
}

int wall_chain(int argc,char** argv) {
    if (argc!=13) throw std::invalid_argument("Use --wall L T b spacing beta seed cold|hot burn blocks batch stride");
    const int L=std::stoi(argv[2]),T=std::stoi(argv[3]),b=std::stoi(argv[4]),spacing=std::stoi(argv[5]);
    const double beta=std::stod(argv[6]);
    const std::string start=argv[8];
    const int burn=std::stoi(argv[9]),blocks=std::stoi(argv[10]),batch=std::stoi(argv[11]),stride=std::stoi(argv[12]);
    if (L<3 || L>64 || b<1 || spacing<1 || L%spacing || T<4*b || T>256 || T%(2*b) ||
        !std::isfinite(beta) || beta<0 || (start!="cold" && start!="hot") ||
        burn<0 || blocks<1 || batch<1 || stride<1 || batch%stride)
        throw std::invalid_argument("Invalid periodic wall measurement");
    Random rng(std::stoull(argv[7]));
    Slab box(L,T,0.,rng,start=="hot",true);
    for (int j=0;j<burn;++j) box.sweep(beta,rng);
    std::cout<<std::setprecision(15)<<"block,p";
    for (int n=0;n<T/(2*b);++n) std::cout<<",full"<<n<<",alias"<<n;
    std::cout<<'\n';
    for (int block=0;block<blocks;++block) {
        std::vector<double> total(T/b+1);
        for (int j=1;j<=batch;++j) {
            box.sweep(beta,rng);
            if (j%stride) continue;
            const auto values=box.wall_differences(spacing,b);
            for (std::size_t i=0;i<total.size();++i) total[i]+=values[i];
        }
        std::cout<<block;
        for (double x:total) std::cout<<','<<x/(batch/stride);
        std::cout<<'\n';
    }
    return 0;
}

int bridge_chain(int argc,char** argv) {
    if (argc!=17)
        throw std::invalid_argument("Use --bridge L T b halfwidth beta seed cold|hot burn blocks batch stride depth meanP meanW meanZ");
    const int L=std::stoi(argv[2]), T=std::stoi(argv[3]), b=std::stoi(argv[4]), half=std::stoi(argv[5]);
    const double beta=std::stod(argv[6]);
    const std::string start=argv[8];
    int burn=std::stoi(argv[9]), blocks=std::stoi(argv[10]),batch=std::stoi(argv[11]),
        stride=std::stoi(argv[12]), depth=std::stoi(argv[13]);
    const std::array<double,3> center{std::stod(argv[14]),std::stod(argv[15]),std::stod(argv[16])};
    if (b<1 || half<1 || half>128 || L>64 || 2*b>=L || L%b || T<4*half || T>256 ||
        T%(2*half) || !std::isfinite(beta) || beta<0 || (start!="cold" && start!="hot") ||
        burn<0 || blocks<1 || batch<1 || stride<1 || batch%stride || depth<1 ||
        !std::all_of(center.begin(),center.end(),[](double v){return std::isfinite(v);}))
        throw std::invalid_argument("Invalid bridge geometry or Markov chain parameters");
    const std::uint64_t seed=std::stoull(argv[7]);
    std::mt19937_64 seed_gen(seed);
    Random outer(seed_gen()), left(seed_gen()), right(seed_gen());
    Slab box(L,T,0.,outer,start=="hot",true);
    for (int j=0;j<burn;++j) box.sweep(beta,outer);
    std::cout<<std::setprecision(15)<<"block";
    for (const char* type:{"s","b1","bm"}) for (const char* pair:{"pp","pw","pz","ww","wz","zz"})
        std::cout<<','<<type<<pair;
    std::cout<<'\n';
    int measurements=0;
    for (int block=0;block<blocks;++block) {
        std::array<double,18> total{};
        for (int j=1;j<=batch;++j) {
            box.sweep(beta,outer);
            if (j%stride) continue;
            const auto obs=box.bridge_pairs(b,half,measurements++%(2*half),depth,beta,left,right,center);
            for (std::size_t k=0;k<total.size();++k) total[k]+=obs[k];
        }
        std::cout<<block;
        for (double v:total) std::cout<<','<<v/(batch/stride);
        std::cout<<'\n';
    }
    return 0;
}

int periodic_chain(int argc, char** argv) {
    const bool multilevel=std::string(argv[1])=="--multilevel";
    if (argc!=(multilevel ? 12 : 11))
        throw std::invalid_argument("Use --periodic L T beta seed cold|hot burn blocks batch stride, or --multilevel with a final inner count");
    const int L=std::stoi(argv[2]), T=std::stoi(argv[3]);
    const double beta=std::stod(argv[4]);
    const std::string start=argv[6];
    const int burn=std::stoi(argv[7]), blocks=std::stoi(argv[8]);
    const int batch=std::stoi(argv[9]), stride=std::stoi(argv[10]);
    const int inner=multilevel ? std::stoi(argv[11]) : 0;
    if (L<3 || L>64 || T<2*lags+2 || T>256 || T%2 || !std::isfinite(beta) || beta<0 ||
        (start!="cold" && start!="hot") || burn<0 || blocks<1 || batch<1 || stride<1 || batch%stride ||
        (multilevel && (T%4 || inner<1)))
        throw std::invalid_argument("Invalid periodic sampling parameters");
    Random rng(std::stoull(argv[5]));
    Slab box(L,T,0.,rng,start=="hot",true);
    for (int i=0;i<burn;++i) box.sweep(beta,rng);
    std::cout<<std::setprecision(13)<<"block,raw,smooth";
    for (int n=0;n<lags;++n) for (const char* name:{"rr","rs","ss"}) std::cout<<",d"<<n<<name;
    std::cout<<'\n';
    int measurement=0;
    for (int block=0;block<blocks;++block) {
        Measurements total{};
        for (int sweep=1;sweep<=batch;++sweep) {
            box.sweep(beta,rng);
            if (sweep%stride) continue;
            auto values=multilevel ? conditional_measurement(box,beta,rng,T,measurement%4,inner)
                                   : time_differences(box.magnetic_slices());
            ++measurement;
            for (std::size_t j=0;j<values.size();++j) total[j]+=values[j];
        }
        std::cout<<block;
        for (double v:total) std::cout<<','<<v/(batch/stride);
        std::cout<<'\n';
    }
    return 0;
}

int main(int argc,char** argv) {
    try {
        if (argc>1 && (std::string(argv[1])=="--open-gram" || std::string(argv[1])=="--open-midpoint"
                      || std::string(argv[1])=="--open-witness"))
            return open_gram_chain(argc,argv);
        if (argc>1 && std::string(argv[1])=="--wall") return wall_chain(argc,argv);
        if (argc>1 && std::string(argv[1])=="--filter") return filter_chain(argc,argv);
        if (argc>1 && std::string(argv[1])=="--bridge") return bridge_chain(argc,argv);
        if (argc>1 && (std::string(argv[1])=="--matched" || std::string(argv[1])=="--momentum" ||
                       std::string(argv[1])=="--ward-pair" || std::string(argv[1])=="--balanced-ward"))
            return matched_chain(argc,argv);
        if (argc>1 && (std::string(argv[1])=="--periodic" || std::string(argv[1])=="--multilevel"))
            return periodic_chain(argc,argv);
        if (argc==2 && std::string(argv[1])=="--self-test") {
            Random rng(271828);
            Slab slab(4,6,2,rng,false);
            const double p=2*std::pow(std::sin(1./24),2);
            if (std::abs(slab.center()[0]-p/6)>1e-13 || std::abs(slab.action()-384*p)>1e-10)
                throw std::runtime_error("Classical background mismatch");
            slab.verify_local_action(rng);
            slab.verify_twist_seam(2.);
            Slab open_box(6,7,0.,rng,true);
            std::vector<bool> observed_times(7,false);
            observed_times[2]=observed_times[5]=true;
            const auto open_all=open_box.matched_slices(2);
            const auto open_selected=open_box.matched_slices(2,true,&observed_times);
            for (int t=0;t<7;++t) for (int i=0;i<3;++i)
                if (std::abs(open_selected[t][i]-(observed_times[t] ? open_all[t][i] : 0.))>2e-13)
                    throw std::runtime_error("Open time selection changed the observables");
            open_box.sweep(2.3,rng,2,8);
            if (open_box.matched_slices(2,true,&observed_times)[2]!=open_selected[2])
                throw std::runtime_error("Open conditional sampling changed its fixed time slice");
            Slab box(3,12,0.,rng,true,true);
            box.verify_local_action(rng);
            const auto initial=box.magnetic_slices();
            const auto moments=time_differences(initial);
            Measurements placements{};
            for (int offset=0;offset<4;++offset) {
                const auto estimate=across_frozen_slices(initial,offset,{.37,-.23});
                for (std::size_t i=0;i<estimate.size();++i) placements[i]+=estimate[i]/4;
            }
            for (std::size_t i=0;i<moments.size();++i) if (std::abs(placements[i]-moments[i])>1e-12)
                throw std::runtime_error("Conditioned pair placements do not recover the ordinary estimator");
            box.rotate_periodic(rng);
            const auto rotated=box.magnetic_slices();
            for (std::size_t t=0;t<initial.size();++t) for (int j=0;j<2;++j)
                if (std::abs(initial[t][j]-rotated[t][j])>1e-12)
                    throw std::runtime_error("Spatial smearing violates gauge invariance");
            Slab physical(6,16,0.,rng,true,true);
            auto matched=physical.matched_slices(2);
            std::vector<bool> requested(16);
            for (int t:{1,5,8}) requested[t]=true;
            const auto selected=physical.matched_slices(2,true,&requested);
            for (int t=0;t<16;++t) for (int i=0;i<3;++i)
                if (std::abs(selected[t][i]-(requested[t] ? matched[t][i] : 0.))>1e-13)
                    throw std::runtime_error("Restricted spatial smearing changed a reflected insertion");
            Random left(10117),right(7717);
            const auto clones=physical.bridge_pairs(2,2,3,1,2.3,left,right,{.4,.3,.05});
            for (int i=0;i<6;++i) if (clones[6+i]!=clones[12+i])
                throw std::runtime_error("The one-sweep clone statistic depends on its label");
            if (physical.matched_slices(2)!=matched)
                throw std::runtime_error("Cloned bridges changed the parent configuration");
            const auto wall=physical.wall_differences(2,2),unit=physical.wall_differences(1,2);
            const auto wall_reference=matched_differences(matched,2,-1,{.1,-.3,.7});
            for (int n=0;n<4;++n) if (unit[2+2*n]!=0. ||
                    std::abs(wall[1+2*n]-wall_reference[3+6*n])>2e-13 ||
                    std::abs(wall[1+2*n]-unit[1+2*n])>2e-13)
                throw std::runtime_error("Wall translation projection lost the spatial zero mode");
            const auto fourier=physical.momentum_slices();
            const auto direct_fourier=momentum_products(fourier,2,-1,true);
            std::vector<double> fourier_cuts(direct_fourier.size());
            for (int cut=0;cut<4;++cut) {
                auto v=momentum_products(fourier,2,cut,true);
                for (std::size_t j=0;j<v.size();++j) fourier_cuts[j]+=v[j]/4;
                const auto balanced=momentum_products(fourier,2,cut,true,true,-.87);
                const auto shifted=momentum_products(fourier,2,cut,true,true,.64);
                for (std::size_t j=0;j<balanced.size();++j)
                    if (std::abs(balanced[j]-shifted[j])>2e-13)
                        throw std::runtime_error("Balanced endpoints depend on the constant shift");
            }
            for (std::size_t j=0;j<fourier_cuts.size();++j)
                if (std::abs(fourier_cuts[j]-direct_fourier[j])>2e-13)
                    throw std::runtime_error("Conditional momentum origins or slab supports disagree");
            const auto direct_block=matched_differences(matched,2,-1,{.13,-.2,.34});
            std::vector<double> restored(direct_block.size());
            for (int cut=0;cut<4;++cut) {
                auto v=matched_differences(matched,2,cut,{.13,-.2,.34});
                for (std::size_t i=0;i<v.size();++i) restored[i]+=v[i]/4;
            }
            for (std::size_t i=0;i<restored.size();++i) if (std::abs(restored[i]-direct_block[i])>2e-13)
                throw std::runtime_error("Thin and thick slab placements disagree");
            physical.rotate_periodic(rng);
            const auto transformed_fourier=physical.momentum_slices();
            for (int t=0;t<16;++t) for (std::size_t i=0;i<fourier[t].size();++i)
                if (std::abs(fourier[t][i]-transformed_fourier[t][i])>2e-12)
                    throw std::runtime_error("A finite-momentum density is gauge dependent");
            auto transformed=physical.matched_slices(2);
            for (int t=0;t<16;++t) for (int i=0;i<3;++i)
                if (std::abs(transformed[t][i]-matched[t][i])>2e-12)
                    throw std::runtime_error("Matched winding or square failed the gauge test");
            double direct=0;
            for (std::size_t t=0;t<initial.size();++t)
                direct+=std::pow(initial[t][1]-initial[(t+1)%initial.size()][1],2)/(2*initial.size());
            if (std::abs(moments[4]-direct)>1e-13) throw std::runtime_error("Temporal difference mismatch");
            box.sweep(2.6,rng,1);
            const auto refreshed=box.magnetic_slices();
            for (int t=1;t<12;t+=4) for (int j=0;j<2;++j)
                if (std::abs(refreshed[t][j]-rotated[t][j])>1e-13)
                    throw std::runtime_error("A frozen spatial slice changed");
            double haar_d0=0, haar_d1=0;
            constexpr int samples=640;
            for (int draw=0;draw<samples;++draw) {
                box.sweep(0.,rng);
                const auto obs=time_differences(box.magnetic_slices());
                haar_d0+=obs[2]/samples;
                haar_d1+=obs[5]/samples;
            }
            const double haar_variance=1./(12*27);
            if (std::abs(haar_d0/haar_variance-1)>.08 || std::abs(haar_d1/haar_variance)>.07)
                throw std::runtime_error("Periodic beta-zero scalar calibration mismatch");
            for (double k:{0.,.6,2.6,12.}) {
                double sum=0;
                for (int i=0;i<100000;++i) sum+=rng.central(k)[0];
                const double expected=k==0?0:std::cyl_bessel_i(2.,k)/std::cyl_bessel_i(1.,k);
                if (std::abs(sum/100000-expected)>.009)
                    throw std::runtime_error("Heat-bath marginal mismatch");
            }
            std::cout<<"geometry, local action, heat bath, spatial smearing and temporal differences passed\n"
                     <<"periodic Haar calibration: D0="<<haar_d0<<" exact="<<haar_variance
                     <<" D1="<<haar_d1<<" exact=0\n"; return 0;
        }
        if (argc!=10)
            throw std::invalid_argument("Use L T beta phi seed cold|hot burn blocks sweeps_per_block");
        const int L=std::stoi(argv[1]), T=std::stoi(argv[2]);
        const double beta=std::stod(argv[3]), phi=std::stod(argv[4]);
        const int burn=std::stoi(argv[7]), blocks=std::stoi(argv[8]), batch=std::stoi(argv[9]);
        const std::string start=argv[6];
        if (L<3 || L>64 || T<4 || T>256 || T%2 || !std::isfinite(beta) || beta<0 ||
            !std::isfinite(phi) || burn<0 || blocks<1 || batch<1 || (start!="cold" && start!="hot"))
            throw std::invalid_argument("Invalid simulation parameters");
        Random rng(std::stoull(argv[5]));
        Slab slab(L,T,phi,rng,start=="hot");
        for (int i=0;i<burn;++i) slab.sweep(beta,rng);
        std::cout<<std::setprecision(13)<<"block,scalar,e1,e2,e3,magnetic\n";
        for (int block=0;block<blocks;++block) {
            std::array<double,5> total{};
            for (int i=0;i<batch;++i) {
                slab.sweep(beta,rng);
                const auto values=slab.center();
                for (int j=0;j<5;++j) total[j]+=values[j];
            }
            std::cout<<block;
            for (double val:total) std::cout<<','<<val/batch;
            std::cout<<'\n';
        }
    } catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
    return 0;
}
