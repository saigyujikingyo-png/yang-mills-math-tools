// A uniformly drawn chord in the exact chain rule. All unobserved links stay dynamic.
#define YM_LAST_PLAQUETTE_NO_MAIN
#include "mixed_paired_last_plaquette.cpp"

namespace force_probe {
using namespace last_square;
bool in_tree(int spatial_site,int d) {
    const int x=spatial_site%side, y=spatial_site/side%side, z=spatial_site/(side*side);
    if (d==1) return x<side-1;
    if (d==2) return x==0 && y<side-1;
    return x==0 && y==0 && z<side-1;
}

struct Reveal {
    std::vector<int> active, fixed_y;
    int rank, target;
    std::array<Q,2> u;
    explicit Reveal(int id) {
        std::vector<int> tree,chords;
        for (int s=0;s<volume;++s) for (int d=1;d<=3;++d)
            (in_tree(s,d)?tree:chords).push_back(4*(4*volume+s)+d);
        if (int(tree.size())!=volume-1 || int(chords.size())!=2*volume+1)
            throw std::logic_error("spatial tree size");
        std::mt19937_64 picker(805915642988321ULL+104921287ULL*id);
        rank=std::uniform_int_distribution<int>(0,chords.size()-1)(picker);
        target=chords[rank];
        Random haar(picker());
        for (auto& q:u) q=haar.haar();
        fixed_y=tree;
        fixed_y.insert(fixed_y.end(),chords.begin(),chords.begin()+rank);
        std::vector<bool> frozen(4*period*volume,false);
        for (int e:fixed_y) frozen[e]=true;
        frozen[target]=true;
        for (int s=0;s<volume;++s) for (int d=1;d<=3;++d) frozen[4*(volume+s)+d]=true;
        for (int e=0;e<4*period*volume;++e) if (!frozen[e]) active.push_back(e);
        if (int(active.size())!=4*period*volume-4*volume-rank) throw std::logic_error("pin count");
    }

    void apply(Field& f,const Field& z,int x,int y)const {
        for (int s=0;s<volume;++s) for (int d=1;d<=3;++d)
            f[4*(volume+s)+d]=z[3*(2*x*volume+s)+d-1];
        for (int e:fixed_y) {
            const int s=e/4-4*volume,d=e%4;
            f[e]=z[3*((2*y+1)*volume+s)+d-1];
        }
        f[target]=u[y];
    }
};

void run(int id,const std::string& path,bool bench,bool density,bool extra) {
    if (id<0||id>=24) throw std::invalid_argument("root must be 0..23");
    const auto z=load_anchors(path);
    const Reveal reveal(id);
    boundary::Lattice box(side,period,true);
    auto active=reveal.active;
    if (density) active.insert(std::lower_bound(active.begin(),active.end(),reveal.target),reveal.target);
    std::cout<<std::setprecision(15)<<"root,rank,s,d,y,x,clone,step,"
             <<(density?"h0,h1,h2,h3\n":"force0,force1,force2,force3\n");
    const int first=extra?2:0;
    for (int y=0;y<2;++y) for (int x=0;x<2;++x) for (int clone=first;clone<first+2;++clone) {
        const std::uint64_t base=271549328622019ULL+642350039ULL*id+82003151ULL*y
                                 +17100281ULL*x+6800233ULL*clone+(density?7133500423ULL:0ULL);
        Random init(base+130043),rng(base+3800233);
        auto f=box.initialize(init,clone%2);
        reveal.apply(f,z,x,y);
        const auto pinned=f;
        const Q u=f[reveal.target];
        const int warm=bench?1:256, records=bench?1:(density?1024:384);
        for (int t=-warm;t<records;++t) {
            for (int e:active) box.update_edge(f,e,beta,rng);
            if (t<0) continue;
            Q h=box.edge_staple(f,reveal.target);
            const double normal=density?0.:dot(h,u);
            for (int i=0;i<4;++i) h[i]=beta*(h[i]-normal*u[i]);
            if ((!density && std::abs(dot(h,u))>4e-13) || dot(h,h)>36*beta*beta+1e-12)
                throw std::logic_error("source outside geometric bound");
            std::cout<<id<<','<<reveal.rank<<','<<reveal.target/4-4*volume<<','<<reveal.target%4
                     <<','<<y<<','<<x<<','<<clone<<','<<t;
            for (double a:h) std::cout<<','<<a;
            std::cout<<'\n';
        }
        for (std::size_t e=0;e<f.size();++e)
            if (!std::binary_search(active.begin(),active.end(),int(e)) && pinned[e]!=f[e])
                throw std::logic_error("pinned force probe changed");
    }
}
}

#ifndef YM_SPATIAL_FORCE_PROBE_NO_MAIN
int main(int argc,char** argv) {
    const std::string mode=argc>1?argv[1]:"";
    if (argc==4 && (mode=="run"||mode=="bench"||mode=="density"||mode=="density-extra"))
        force_probe::run(std::stoi(argv[2]),argv[3],mode=="bench",mode=="density"||mode=="density-extra",mode=="density-extra");
    else throw std::invalid_argument("run/bench/density/density-extra root archived-slices.f64");
}
#endif
