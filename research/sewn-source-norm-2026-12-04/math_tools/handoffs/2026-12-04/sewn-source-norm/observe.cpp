// Equal-time-separation products across adjacent slabs of one ordinary Wilson circle.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

namespace sewn {
using boundary::Field;
using boundary::Lattice;
using Triple = std::array<double, 3>;
using Profile = std::array<Triple, 13>;
constexpr int side = 4, volume = 64, period = 288, width = 12, blocks = period / width;
constexpr double beta = 2.299188;

int neighbor(int x, int axis) {
    const int stride = 1 << (2 * axis);
    return x + stride * ((x / stride) % side == side - 1 ? 1 - side : 1);
}

std::uint64_t stream(std::uint64_t value) {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

Q link_mean(const Lattice& box, const Field& f, int e) {
    Q staple = box.edge_staple(f, e);
    const double norm = std::sqrt(dot(staple, staple));
    if (norm == 0) return Q{};
    const double k = beta * norm;
    double ratio = 0;
    for (int j = 36; j >= 1; --j) ratio = k / (2 * (j + 1) + k * ratio);
    for (double& value : staple) value *= ratio / norm;
    return staple;
}

Triple magnetic(const Lattice& box, const Field& f, int t, bool integrate) {
    const int base = 4 * volume * t;
    std::array<Q, 4 * volume> means{};
    if (integrate) {
        for (int x = 0; x < volume; ++x) for (int d = 1; d <= 3; ++d)
            means[4*x+d] = link_mean(box, f, base + 4*x+d);
    }
    Triple face{};
    for (int i = 0; i < 3; ++i) for (int j = i+1; j < 3; ++j) {
        for (int x = 0; x < volume; ++x) {
            const int a = 4*x+i+1, b = 4*neighbor(x,i)+j+1;
            const int c = 4*x+j+1, d = 4*neighbor(x,j)+i+1;
            const Q& u = f[base+a]; const Q& v = f[base+b];
            const Q& w = f[base+c]; const Q& z = f[base+d];
            const Q uv = mul(u,v), wz = mul(w,z);
            double value = dot(uv,wz);
            if (integrate) {
                value = (dot(mul(means[a],v),wz) + dot(mul(u,means[b]),wz)
                       + dot(uv,mul(means[c],z)) + dot(uv,mul(w,means[d]))) / 4;
            }
            face[3-i-j] += value;
        }
    }
    Triple out{};
    for (int n = 0; n < 3; ++n) out[n] = (face[(n+2)%3] - face[(n+1)%3]) / 8;
    return out;
}

void copy_slab(Field& slab, const Field& parent, int start) {
    for (int t = 0; t <= width; ++t) {
        const int offset = 4 * volume * ((start+t) % period);
        std::copy_n(parent.begin()+offset, 4*volume, slab.begin()+4*volume*t);
    }
}

void sweep_slab(const Lattice& box, Field& slab, Random& rng) {
    for (int t = 0; t < width; ++t) for (int x = 0; x < volume; ++x) {
        const int base = 4*(t*volume+x);
        box.update_edge(slab, base, beta, rng);
        if (t > 0) for (int d = 1; d <= 3; ++d) box.update_edge(slab, base+d, beta, rng);
    }
}

Profile profile(const Lattice& box, Field& slab, std::uint64_t seed) {
    Profile out{};
    out[0] = magnetic(box,slab,0,false);
    out[width] = magnetic(box,slab,width,false);
    Random rng(seed);
    int reads = 0;
    for (int sweep = 1; sweep <= 64; ++sweep) {
        sweep_slab(box, slab, rng);
        if (sweep < 8 || sweep % 4 != 0) continue;
        ++reads;
        for (int t = 1; t < width; ++t) {
            const auto m = magnetic(box,slab,t,true);
            for (int i = 0; i < 3; ++i) out[t][i] += m[i];
        }
    }
    if (reads != 15 || magnetic(box,slab,0,false) != out[0] ||
        magnetic(box,slab,width,false) != out[width]) throw std::logic_error("slab wall or read count");
    for (int t = 1; t < width; ++t) for (double& value : out[t]) value /= reads;
    return out;
}

std::vector<double> products(const std::array<Profile,blocks>& arms) {
    std::vector<double> out;
    for (int lag = 2; lag <= 6; ++lag) for (int u = 0; u <= lag/2; ++u) {
        const int v = lag-u;
        double sum = 0;
        for (int wall = 0; wall < blocks; ++wall) {
            const auto& left = arms[(wall+blocks-1)%blocks];
            const auto& right = arms[wall];
            if (left[width] != right[0]) throw std::logic_error("unsewn wall");
            for (int axis = 0; axis < 3; ++axis)
                sum += left[width-u][axis]*right[v][axis] + left[width-v][axis]*right[u][axis];
        }
        out.push_back(sum/(6*blocks));
    }
    return out;
}

void fixture() {
    Lattice full(side,period,true), local(side,width+1,false);
    Random rng(471703);
    Field f=full.initialize(rng,true), slab((width+1)*4*volume);
    const int start=period-5;
    copy_slab(slab,f,start);
    for (int t=0; t<=width; ++t) for (bool integrate : {false,true}) {
        if (integrate && (t==0 || t==width)) continue;
        const auto m=magnetic(local,slab,t,integrate);
        if (m!=magnetic(full,f,(start+t)%period,integrate)) throw std::logic_error("periodic wrap");
        if (std::abs(m[0]+m[1]+m[2])>1e-13) throw std::logic_error("shear signs");
    }
    // Test the half trace and sign using independent oriented quaternion walks.
    Triple direct{};
    for (int n=0;n<3;++n) for (int d : {(n+1)%3,(n+2)%3}) for (int x=0;x<volume;++x) {
        auto get=[&](int y,int k){return slab[4*(5*volume+y)+k+1];};
        Q face=mul(mul(get(x,d),get(neighbor(x,d),n)),
                   mul(inverse(get(neighbor(x,n),d)),inverse(get(x,n))));
        direct[n]+=(d==(n+1)%3?1:-1)*face[0]/8;
    }
    auto raw=magnetic(local,slab,5,false);
    for (int n=0;n<3;++n) if (std::abs(raw[n]-direct[n])>1e-13) throw std::logic_error("raw M");
    auto gauge=slab;
    std::vector<Q> g((width+1)*volume);
    for (auto& q:g) q=rng.haar();
    for (int t=0;t<=width;++t) for (int x=0;x<volume;++x) for (int d=0;d<=3;++d) {
        if (d==0 && t==width) continue;
        const int s=t*volume+x, target=d ? t*volume+neighbor(x,d-1) : s+volume;
        gauge[4*s+d]=mul(mul(g[s],slab[4*s+d]),inverse(g[target]));
    }
    for (bool integrate:{false,true}) {
        auto a=magnetic(local,slab,5,integrate), b=magnetic(local,gauge,5,integrate);
        for(int n=0;n<3;++n) if(std::abs(a[n]-b[n])>2e-12) throw std::logic_error("gauge");
    }
    auto before=slab;
    sweep_slab(local,slab,rng);
    for (int t : {0,width}) for (int x=0;x<volume;++x) for (int d=1;d<=3;++d) {
        auto e=4*(t*volume+x)+d;
        if (before[e]!=slab[e]) throw std::logic_error("spatial pin moved");
    }
    if (before[0]==slab[0]) throw std::logic_error("temporal link frozen");
}
}

int main(int argc, char** argv) {
    using namespace sewn;
    if (argc==2 && std::string(argv[1])=="--fixture") {fixture(); return 0;}
    if (argc!=5) return 2;
    const int chain=std::stoi(argv[1]), frames=std::stoi(argv[2]);
    const auto offset=paired::stream_offset(side,chain);
    Random rng(std::stoull(argv[3])+offset);
    const auto seed=std::stoull(argv[4])+offset;
    Lattice full(side,period,true), local(side,width+1,false);
    Field parent=full.initialize(rng,chain%2), slab((width+1)*4*volume);
    for(int i=0;i<480;++i) full.sweep(parent,beta,rng);
    for(int fr=0;fr<frames;++fr) {
        for(int k=0;k<8;++k) full.sweep(parent,beta,rng);
        std::array<Profile,blocks> arms{};
        for(int j=0;j<blocks;++j) {
            const int start=(fr+chain)%width+j*width;
            copy_slab(slab,parent,start);
            arms[j]=profile(local,slab,stream(seed+fr*blocks+j));
        }
        const auto ids=paired::field_id(parent);
        auto row=products(arms);
        std::cout.write(reinterpret_cast<const char*>(ids.data()),2*sizeof(double));
        std::cout.write(reinterpret_cast<const char*>(row.data()),row.size()*sizeof(double));
    }
    return std::cout ? 0 : 3;
}
