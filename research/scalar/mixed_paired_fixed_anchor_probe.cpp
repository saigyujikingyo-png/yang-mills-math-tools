// Randomised half-seam forces, with four unchanged full Wilson spatial slices.
#include "ym_reflected_seams_core.hpp"
#include <fstream>
#include <iomanip>

namespace fixed_anchor {
using reflected::ArmRng;
using reflected::CirclePair;
using reflected::Field;
using reflected::SpinMean;
constexpr int side = 12, period = 6;
constexpr double beta = reflected::beta;

int plane_index(int which) {
    return period * (which / 2) + (which % 2 ? 4 : 1);
}

Field extract(const Field& field, int l) {
    const int stride = 3*l*l*l;
    Field z(4*stride);
    for (int w=0; w<4; ++w)
        std::copy_n(field.begin()+stride*plane_index(w), stride, z.begin()+stride*w);
    return z;
}

void install(Field& field, const Field& z, int l, bool swap) {
    const int stride = 3*l*l*l;
    if (int(z.size())!=4*stride) throw std::logic_error("invalid full four-slice anchor");
    for (int w=0; w<4; ++w) {
        const int from = swap && w%2==0 ? (w+2)%4 : w;
        std::copy_n(z.begin()+stride*from, stride, field.begin()+stride*plane_index(w));
    }
}

Field load(const std::string& file) {
    Field z(12*side*side*side);
    std::ifstream in(file, std::ios::binary);
    if (!in.read(reinterpret_cast<char*>(z.data()), z.size()*sizeof(Q)) ||
        in.peek()!=std::char_traits<char>::eof()) throw std::runtime_error("bad anchor file");
    return z;
}

double temperature(int root, int stratum) {
    Random uniform(382703110408567ULL+504100331ULL*root);
    double u=0;
    for (int j=0; j<=stratum; ++j) u=uniform.uniform();
    return (stratum+u)/8;
}

void root(int id, const std::string& path) {
    const std::uint64_t seed=982036400380013ULL+909175417ULL*id;
    Random init(seed+318283), anchor(seed+8204737);
    ArmRng a(seed+26001157), b(seed+55001627);
    std::array<ArmRng*,2> arms{&a,&b};
    CirclePair box(side,0,0);
    const SpinMean diagonal(beta), cross(0);
    Field field=box.initialize(init,id%2);
    const int warm=id%4<2?512:896;
    for (int i=0; i<warm; ++i) box.sweep(field,anchor,arms,diagonal,cross);
    const Field z=extract(field,side);
    std::ofstream out(path,std::ios::binary);
    if (!out.write(reinterpret_cast<const char*>(z.data()),z.size()*sizeof(Q)))
        throw std::runtime_error("failed to write anchor");
}

void node(int id, int stratum, const std::string& path, bool bench) {
    const Field z=load(path);
    const double s=temperature(id,stratum);
    CirclePair box(side,s,s);
    const SpinMean diagonal(beta*(1-s)), cross(beta*s);
    std::cout<<std::setprecision(17)<<"root,stratum,stream,swap,step,s,raw,rb1,rb4,rb8\n";
    for (int stream=0; stream<2; ++stream) for (int swap=0; swap<2; ++swap) {
        const std::uint64_t seed=1716892241005003ULL+520049873ULL*id+
                                 130003771ULL*stratum+17000039ULL*stream+4700033ULL*swap;
        Random init(seed+208007);
        ArmRng rng(seed+6001019);
        Field f=box.initialize(init,stream);
        install(f,z,side,swap);
        const Field actual_anchor=extract(f,side);
        const int warm=bench?2:192, records=bench?3:160;
        for (int i=0; i<warm; ++i) {
            box.update_bulk(f,0,rng);
            box.update_seam<false>(f,0,rng,diagonal,cross);
        }
        for (int i=0; i<records; ++i) {
            box.update_bulk(f,0,rng);
            double raw=0, one=0, four=0, acc=0;
            for (int layer=0; layer<8; ++layer) {
                const auto h=box.update_seam<true>(f,0,rng,diagonal,cross);
                acc+=h.rb;
                if (layer==0) { raw=h.raw; one=h.rb; }
                if (layer==3) four=acc/4;
            }
            std::cout<<id<<','<<stratum<<','<<stream<<','<<swap<<','<<i<<','<<s
                     <<','<<raw<<','<<one<<','<<four<<','<<acc/8<<'\n';
        }
        if (actual_anchor!=extract(f,side)) throw std::logic_error("anchor changed");
    }
}

void check() {
    const int l=4, v=l*l*l;
    CirclePair box(l,.31,.31);
    Random random(410823741ULL);
    Field f=box.initialize(random,true), g=f, blank=box.initialize(random,false);
    auto flip=[](int p){return period*((p%6<3)?1-p/6:p/6)+p%6;};
    for (int p=0; p<12; ++p)
        std::copy_n(f.begin()+p*3*v,3*v,g.begin()+flip(p)*3*v);
    std::vector<std::array<int,2>> old;
    for (int t=0; t<6; ++t)
        for (int crossed=0; crossed<=(t==2||t==5); ++crossed)
            for (int c=0; c<2; ++c)
                old.push_back({6*c+t,6*(c^crossed)+(t+1)%6});
    for (int j=0; j<16; ++j) {
        const std::array<int,2> mate{flip(old[j][0]),flip(old[j][1])};
        const auto found=std::find(old.begin(),old.end(),mate);
        if (found==old.end()) throw std::logic_error("flip has no compatible time-link group");
        std::copy_n(f.begin()+(36+j)*v,v,g.begin()+(36+(found-old.begin()))*v);
    }
    install(blank,extract(f,l),l,true);
    if (extract(blank,l)!=extract(g,l)) throw std::logic_error("wrong anchor permutation");
    const auto a=box.actions(f), b=box.actions(g);
    auto derivative=[](const auto& p){return beta*(p[3]+p[4]-p[1]-p[2]);};
    double err=std::abs(derivative(a)+derivative(b));
    auto logweight=[](const auto& p,double s){
        return beta*(p[0]+(1-s)*(p[1]+p[2]+p[5]+p[6])+s*(p[3]+p[4]+p[7]+p[8]));};
    err=std::max(err,std::abs(logweight(a,.31)-logweight(b,.69)));
    const double c=.312135*beta;
    const SpinMean mean(c);
    for (double h: {.000251,.12873,2.815791,5.946321}) {
        double truth=h*std::cyl_bessel_i(2,c*h)/std::cyl_bessel_i(1,c*h);
        if (std::abs(mean(h)-truth)>1e-12) throw std::logic_error("incorrect checker force");
    }
    if (err>1e-10) throw std::logic_error("s<->1-s relabelling incorrect");
    for(int i=0;i<24;++i)for(int j=0;j<4;++j)
        if(!(8*temperature(i,j)>=j&&8*temperature(i,j)<j+1)) throw std::logic_error("stratum");
    std::cout<<"complete field relabelling, force sign, Bessel force, full anchors, and strata passed; max "
             <<err<<'\n';
}
}

int main(int argc,char** argv) {
    using namespace fixed_anchor;
    if (argc==2 && std::string(argv[1])=="check") { check(); return 0; }
    if (argc<4) throw std::invalid_argument("check | root id path | node id stratum path");
    const int id=std::stoi(argv[2]);
    if (id<0||id>=24) throw std::invalid_argument("root");
    if (argc==4 && std::string(argv[1])=="root") { root(id,argv[3]); return 0; }
    if (argc==5 && (std::string(argv[1])=="node"||std::string(argv[1])=="bench")) {
        int j=std::stoi(argv[3]);
        if(j<0||j>=4) throw std::invalid_argument("stratum");
        node(id,j,argv[4],std::string(argv[1])=="bench"); return 0;
    }
    throw std::invalid_argument("unexpected arguments");
}
