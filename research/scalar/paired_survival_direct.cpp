// Independent same-root SU(2) Wilson survival observations on a 2^3 x 8 circle.
// Time links are integrated over the two spatial sublattices. All rejection
// restarts generate the entire rejected branch, including predecessor slices.
#define YM_PROJECTED_WILSON_NO_MAIN
#include "mixed_character_overlap.cpp"
#include <sstream>

namespace direct {
constexpr int volume = 8, period = 8;
using Spatial = std::array<Q, 3 * volume>;
using Temporal = std::array<Q, volume>;
constexpr std::array<int, 6> magnetic_cover{0, 3, 8, 16, 20, 22};
constexpr std::array<int, 4> even{0, 3, 5, 6}, odd{1, 2, 4, 7};

void add(Q& sum, const Q& term) {
    for (int j = 0; j < 4; ++j) sum[j] += term[j];
}

Q signed_link(const Spatial& field, int link) {
    return link > 0 ? field[link-1] : inverse(field[-link-1]);
}

class MagneticGeometry {
    std::array<std::array<std::array<int, 3>, 4>, 6> paths{};
public:
    std::array<int, 18> free_links{};
    std::array<Loop, 24> faces{};
    MagneticGeometry() {
        std::array<int, 6> counts{};
        int free_count = 0, face_count = 0;
        for (int e = 0; e < 24; ++e)
            if (std::find(magnetic_cover.begin(), magnetic_cover.end(), e) == magnetic_cover.end())
                free_links.at(free_count++) = e;
        auto id = [](int v, int i) { return 1 + 3*v + i; };
        for (int v = 0; v < volume; ++v) for (int i = 0; i < 3; ++i) for (int j = i+1; j < 3; ++j) {
            const Loop face{id(v,i), id(v^(1<<i),j), -id(v^(1<<j),i), -id(v,j)};
            faces.at(face_count++) = face;
            int hits = 0;
            for (int p = 0; p < 4; ++p) {
                auto it = std::find(magnetic_cover.begin(), magnetic_cover.end(), std::abs(face[p])-1);
                if (it == magnetic_cover.end()) continue;
                ++hits;
                const int k = int(it - magnetic_cover.begin());
                const int a = face[(p+1)%4], b = face[(p+2)%4], c = face[(p+3)%4];
                paths[k].at(counts[k]++) = face[p] > 0 ? std::array<int,3>{-c,-b,-a}
                                                        : std::array<int,3>{a,b,c};
            }
            if (hits != 1) throw std::logic_error("magnetic cover");
        }
        if (free_count != 18 || *std::min_element(counts.begin(), counts.end()) != 4)
            throw std::logic_error("magnetic incidence");
    }
    Q staple(const Spatial& field, int k) const {
        Q sum{};
        for (const auto& p : paths[k])
            add(sum, mul(mul(signed_link(field,p[0]), signed_link(field,p[1])), signed_link(field,p[2])));
        return sum;
    }
    double energy(const Spatial& field) const {
        double energy = 0;
        for (const auto& f : faces)
            energy += dot(mul(signed_link(field,f[0]), signed_link(field,f[1])),
                          inverse(mul(signed_link(field,f[2]), signed_link(field,f[3]))));
        return energy;
    }
};

Q electric_staple(const Spatial& low, const Spatial& high, const Temporal& h, int g, int v) {
    Q sum{};
    for (int i = 0; i < 3; ++i) {
        const int w = v^(1<<i);
        add(sum, mul(mul(low[3*v+i], h[w]), inverse(high[3*(v^g)+i])));
        add(sum, mul(mul(inverse(low[3*w+i]), h[w]), high[3*(w^g)+i]));
    }
    return sum;
}

// For k <= c, A(k)=sum_n (k^2/4)^n/(n!(n+1)!). Draw a count with
// probabilities proportional to the terms at c, via a Poisson(c^2/8)
// proposal accepted with probability 2^n/(n+1)!. Conditional on that count
// n, accept with probability (k^2/c^2)^n. No Bessel truncation or quadrature.
class SphereEnvelope {
    double poisson_zero;
public:
    explicit SphereEnvelope(double c) : poisson_zero(std::exp(-c*c/8)) {}
    int count(Random& rng) const {
        for (;;) {
            int n = 0;
            double p = rng.uniform();
            while (p > poisson_zero) { ++n; p *= rng.uniform(); }
            int j = 2;
            while (j <= n && rng.uniform() < 2./(j+1)) ++j;
            if (j > n) return n;
        }
    }
    static bool powers(Random& rng, double s, int n) {
        if (!(s >= 0 && s <= 1 + 2e-14)) throw std::logic_error("staple envelope");
        for (int j = 0; j < n; ++j) if (rng.uniform() >= s) return false;
        return true;
    }
};

struct Counts {
    std::uint64_t magnet_tries = 0, magnet_accept = 0, seam_tries = 0, seam_accept = 0;
};
struct Root {
    std::array<Spatial, period> slices;
    std::array<int, period> shift{};
};

class Sampler {
    double beta;
    Random rng;
    MagneticGeometry geom;
    SphereEnvelope magnetic, electric;
    int label() { return int(4*rng.uniform()); }
    void draw_slice(Spatial& x) {
        for (;;) {
            ++cost.magnet_tries;
            for (int e : geom.free_links) x[e] = rng.haar();
            std::array<Q, 6> sums;
            bool accepted = true;
            for (int i = 0; i < 6; ++i) {
                sums[i] = geom.staple(x,i);
                if (!SphereEnvelope::powers(rng, dot(sums[i],sums[i])/16, magnetic.count(rng))) {
                    accepted = false;
                    break;
                }
            }
            if (!accepted) continue;
            for (int i = 0; i < 6; ++i) {
                double r = std::sqrt(dot(sums[i], sums[i]));
                if (r == 0.) x[magnetic_cover[i]] = rng.haar();
                else {
                    for (double& q : sums[i]) q /= r;
                    x[magnetic_cover[i]] = mul(sums[i], rng.central(beta*r));
                }
            }
            ++cost.magnet_accept;
            return;
        }
    }
    bool connect(const Spatial& low, const Spatial& high, int g) {
        ++cost.seam_tries;
        Temporal h;
        bool initialized = false;
        for (int v : even) {
            int n = electric.count(rng);
            if (n == 0) continue;
            if (!initialized) {
                for (int w : odd) h[w] = rng.haar();
                initialized = true;
            }
            const Q s = electric_staple(low,high,h,g,v);
            if (!SphereEnvelope::powers(rng, dot(s,s)/36, n)) return false;
        }
        ++cost.seam_accept;
        return true;
    }
    void open_root(Root& root, int begin, int end) {
        if (end-begin == 1) { draw_slice(root.slices[begin]); return; }
        const int middle = (begin+end)/2;
        do {
            open_root(root,begin,middle);
            open_root(root,middle,end);
            root.shift[middle-1] = middle == 1 ? label() : 0;
        } while (!connect(root.slices[middle-1],root.slices[middle],root.shift[middle-1]));
    }
    void circle(Root& root) {
        do {
            open_root(root,0,period);
            root.shift[period-1] = label();
        } while (!connect(root.slices[period-1],root.slices[0],root.shift[period-1]));
    }
    int two_step(const Spatial& z, const Spatial& end) {
        Spatial first;
        for (;;) {
            draw_slice(first);
            int g = label();
            if (connect(z,first,g) && connect(first,end,0)) return chars::character(g);
        }
    }
    // Two one-step open branches give exact endpoint tilts. Rejecting their
    // common seam restarts both. The spatial slice at depth two is returned.
    int three_step(const Spatial& z, const Spatial& end, Spatial& second) {
        Spatial first;
        int g;
        do {
            do { draw_slice(first); g = label(); } while (!connect(z,first,g));
            do { draw_slice(second); } while (!connect(second,end,0));
        } while (!connect(first,second,0));
        return chars::character(g);
    }
    int active(const Spatial& z, const Spatial& end, int& tries) {
        Spatial second;
        for (;;) {
            ++tries;
            int raw = three_step(z,end,second);
            if (raw == two_step(z,second)) return raw;
        }
    }
public:
    Counts cost;
    Sampler(double b, std::uint64_t seed) : beta(b), rng(seed), magnetic(4*b), electric(6*b) {
        if (!std::isfinite(beta) || beta < 0 || beta > 4) throw std::invalid_argument("beta");
    }
    void observe(std::ostream& out, int row) {
        cost = {};
        Root root;
        circle(root);
        const auto& z = root.slices[0];
        const int left = chars::character(root.shift[0]), right = chars::character(root.shift[period-1]);
        const int first_left = two_step(z,root.slices[2]), first_right = two_step(z,root.slices[6]);
        const bool alive = left == first_left && right == first_right;
        int second_left = 0, second_right = 0, tries_left = 0, tries_right = 0;
        if (alive) {
            second_left = active(z,root.slices[3],tries_left);
            second_right = active(z,root.slices[5],tries_right);
        }
        const bool survived = alive && left == second_left && right == second_right;
        out << row << ',' << left << ',' << right << ',' << first_left << ',' << first_right << ','
            << second_left << ',' << second_right << ',' << alive << ',' << survived << ','
            << tries_left << ',' << tries_right << ',' << cost.magnet_tries << ',' << cost.magnet_accept
            << ',' << cost.seam_tries << ',' << cost.seam_accept << ',' << geom.energy(z)/24 << '\n';
    }
    void check() {
        // Compare the two decompositions to an independently-built 4D Wilson
        // plaquette sum, including all possible seam types and temporal reversal.
        chars::Box box(period,beta);
        for (int rep = 0; rep < 48; ++rep) {
            auto full = box.initial(rng,true);
            chars::Labels gs(period);
            std::array<Spatial,period> xs;
            std::array<Temporal,period> hs;
            for (int t = 0; t < period; ++t) for (int v = 0; v < volume; ++v) {
                hs[t][v] = full[chars::id(t*volume+v,0)];
                for (int i = 0; i < 3; ++i) xs[t][3*v+i] = full[chars::id(t*volume+v,i+1)];
            }
            double total = 0;
            for (int t = 0; t < period; ++t) {
                const int g = gs[t] = (t+rep)%4;
                const Spatial& low = xs[t]; const Spatial& high = xs[(t+1)%period];
                double m = 0, e = 0, reversed = 0;
                for (int j = 0; j < 6; ++j) m += dot(low[magnetic_cover[j]],geom.staple(low,j));
                if (std::abs(m-geom.energy(low)) > 1e-11) throw std::logic_error("magnetic action");
                Temporal back;
                for (int v = 0; v < volume; ++v) back[v] = inverse(hs[t][v^g]);
                for (int v : even) {
                    e += dot(hs[t][v], electric_staple(low,high,hs[t],g,v));
                    reversed += dot(back[v], electric_staple(high,low,back,g,v));
                }
                if (std::abs(e-reversed) > 1e-11) throw std::logic_error("time reflection");
                total += m+e;
            }
            if (std::abs(total-box.action(full,gs)) > 1e-10) throw std::logic_error("4D Wilson action");
        }
    }
};
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--check") {
        direct::Sampler(.25,25201202).check();
        std::cout << "48 independent full 2^3 x 8 actions and all reversed seam types agree\n";
        return 0;
    }
    if (argc != 4) { std::cerr << "usage: sampler beta seed roots\n"; return 2; }
    direct::Sampler sampler(std::stod(argv[1]),std::stoull(argv[2]));
    const int count = std::stoi(argv[3]);
    if (count < 1) return 2;
    std::cout << "root,left,right,first_left,first_right,second_left,second_right,E1,E2,"
                 "active_tries_left,active_tries_right,magnetic_proposals,magnetic_accepts,"
                 "seam_proposals,seam_accepts,reference_spatial_plaquette\n" << std::setprecision(12);
    for (int i = 0; i < count; ++i) sampler.observe(std::cout,i);
}
