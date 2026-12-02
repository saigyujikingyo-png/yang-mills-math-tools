// Four coupled spatial links on an ordinary periodic Wilson circle, with a pinned prefix.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <fstream>
#include <iomanip>

namespace last_square {
using boundary::Field;
using Four=std::array<Q,4>;
constexpr int side=12, period=6, volume=side*side*side;
constexpr double beta=2.299188;

int neighbor(int site,int direction) {
    const int stride=std::array<int,4>{volume,1,side,side*side}[direction];
    const int length=direction==0?period:side;
    return site+stride*(site/stride%length==length-1?1-length:1);
}

double trace(const Four& q) {
    return dot(mul(q[0],q[1]),mul(q[3],q[2]));
}

std::array<int,4> square_at(int id) {
    const int s=4*volume+(1+5*id)%side+side*((3+7*id)%side)+side*side*((4+11*id)%side);
    const int i=1+id%3, j=1+(id+1)%3;
    return {4*s+i,4*neighbor(s,i)+j,4*neighbor(s,j)+i,4*s+j};
}

Four four_links(const Field& f,const std::array<int,4>& edges) {
    return {f[edges[0]],f[edges[1]],f[edges[2]],f[edges[3]]};
}

// Every staple from the common plaquette contains the other three marked links.
// Zeroing all four removes exactly that plaquette from each of the four staples.
Four external_sources(const boundary::Lattice& box,Field& f,const std::array<int,4>& edges) {
    const auto old=four_links(f,edges);
    for (int e:edges) f[e]=Q{};
    Four fields;
    for (int i=0;i<4;++i) {
        fields[i]=box.edge_staple(f,edges[i]);
        for (double& a:fields[i]) a*=beta;
    }
    for (int i=0;i<4;++i) f[edges[i]]=old[i];
    return fields;
}

Field load_anchors(const std::string& path) {
    Field z(12*volume);
    std::ifstream in(path,std::ios::binary);
    if (!in.read(reinterpret_cast<char*>(z.data()),z.size()*sizeof(Q)) ||
        in.peek()!=std::char_traits<char>::eof()) throw std::runtime_error("invalid archived anchors");
    for (const auto& q:z) if (!(std::abs(dot(q,q)-1)<4e-12))
        throw std::runtime_error("invalid archived link");
    return z;
}

Four install(Field& f,const Field& z,int x,int y,const std::array<int,4>& edges) {
    Four observed;
    for (int s=0;s<volume;++s) for (int d=1;d<=3;++d) {
        f[4*(volume+s)+d]=z[3*(2*x*volume+s)+d-1];
        int e=4*(4*volume+s)+d;
        const Q& value=z[3*((2*y+1)*volume+s)+d-1];
        auto it=std::find(edges.begin(),edges.end(),e);
        if (it==edges.end()) f[e]=value;
        else observed[it-edges.begin()]=value;
    }
    return observed;
}

std::vector<int> dynamic_edges(const std::array<int,4>& marked) {
    std::vector<int> active;
    for (int e=0;e<4*period*volume;++e) {
        const int t=e/(4*volume);
        if (e%4==0 || (t!=1 && t!=4) || std::find(marked.begin(),marked.end(),e)!=marked.end())
            active.push_back(e);
    }
    if (int(active.size())!=18*volume+4) throw std::logic_error("wrong dynamic edge count");
    return active;
}

Four magnetic_reference(const boundary::Lattice& box,const Field& f,const std::array<int,4>& marked) {
    Field spatial=f;
    for (std::size_t e=0;e<spatial.size();e+=4) spatial[e]=Q{};
    return external_sources(box,spatial,marked);
}

// Sufficient statistics for the character sum and the reference-adjusted log density.
using Stats=std::array<double,6>;
Stats stats(const Four& fields,const Four& reference,const Four& observed) {
    Stats out{};
    Four axes=fields;
    for (int i=0;i<4;++i) {
        const double k=std::sqrt(dot(fields[i],fields[i]));
        out[i]=k;
        if (k>0) for (double& a:axes[i]) a/=k;
        else axes[i]=identity;
        out[5]+=dot(fields[i],observed[i])-dot(reference[i],observed[i]);
    }
    out[4]=trace(axes);
    return out;
}

void run(int id,const std::string& path,bool bench) {
    if (id<0||id>=24) throw std::invalid_argument("root must be 0..23");
    boundary::Lattice box(side,period,true);
    const Field z=load_anchors(path);
    const auto marked=square_at(id);
    const auto active=dynamic_edges(marked);
    std::cout<<std::setprecision(15)<<"root,y,x,stream,step,k1,k2,k3,k4,trace_axes,temporal_dot\n";
    for (int y=0;y<2;++y) for (int x=0;x<2;++x) for (int stream=0;stream<2;++stream) {
        const std::uint64_t base=358032715709123ULL+795104389ULL*id+174041771ULL*y
                                +41003903ULL*x+9300173ULL*stream;
        Random init(base+36109),rng(base+6201743);
        Field f=box.initialize(init,stream);
        const Four observed=install(f,z,x,y,marked);
        const Four reference=magnetic_reference(box,f,marked);
        const Field pinned=f;
        const int warm=bench?1:256, records=bench?1:256;
        for (int t=-warm;t<records;++t) {
            for (const int e:active) box.update_edge(f,e,beta,rng);
            if (t<0) continue;
            auto row=stats(external_sources(box,f,marked),reference,observed);
            std::cout<<id<<','<<y<<','<<x<<','<<stream<<','<<t;
            for (double a:row) std::cout<<','<<a;
            std::cout<<'\n';
        }
        for (std::size_t e=0;e<f.size();++e)
            if (!std::binary_search(active.begin(),active.end(),int(e)) && pinned[e]!=f[e])
                throw std::logic_error("pinned link changed");
    }
}

double all_faces(const Field& f) {
    double action=0;
    for (int s=0;s<period*volume;++s) for (int i=0;i<4;++i) for (int j=i+1;j<4;++j)
        action+=beta*dot(mul(f[4*s+i],f[4*neighbor(s,i)+j]),mul(f[4*s+j],f[4*neighbor(s,j)+i]));
    return action;
}

void check() {
    boundary::Lattice box(side,period,true);
    Random rng(79413549008711ULL);
    auto f=box.initialize(rng,true),g=f;
    std::vector<Q> gauge(period*volume);
    for (Q& q:gauge) q=rng.haar();
    for (int s=0;s<period*volume;++s) for (int d=0;d<4;++d)
        g[4*s+d]=mul(mul(gauge[s],f[4*s+d]),inverse(gauge[neighbor(s,d)]));
    double max_action=0,max_gauge=0,max_source=0;
    for (int id=0;id<24;++id) {
        const auto edges=square_at(id);
        const auto active=dynamic_edges(edges);
        const auto f0=four_links(f,edges), h=external_sources(box,f,edges);
        const auto b=magnetic_reference(box,f,edges);
        const auto stat=stats(h,b,f0);
        const auto transformed=stats(external_sources(box,g,edges),magnetic_reference(box,g,edges),four_links(g,edges));
        for (int i=0;i<6;++i) max_gauge=std::max(max_gauge,std::abs(stat[i]-transformed[i]));
        Field another=f;
        for (int e:edges) another[e]=rng.haar();
        const auto f1=four_links(another,edges), h1=external_sources(box,another,edges);
        double block=beta*(trace(f1)-trace(f0));
        for (int i=0;i<4;++i) {
            block+=dot(h[i],f1[i])-dot(h[i],f0[i]);
            for (int a=0;a<4;++a) max_source=std::max(max_source,std::abs(h[i][a]-h1[i][a]));
        }
        max_action=std::max(max_action,std::abs((all_faces(another)-all_faces(f))-block));
    }
    if (max_action>1e-9||max_gauge>5e-13||max_source!=0)
        throw std::logic_error("four-link action or orientation failed");
    std::cout<<std::setprecision(10)<<"24 oriented squares, independent full action error "<<max_action
             <<", local gauge error "<<max_gauge<<", marked-edge dependence "<<max_source<<"\n";
}
}

#ifndef YM_LAST_PLAQUETTE_NO_MAIN
int main(int argc,char** argv) {
    if (argc==2&&std::string(argv[1])=="check") last_square::check();
    else if (argc==4&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"))
        last_square::run(std::stoi(argv[2]),argv[3],std::string(argv[1])=="bench");
    else throw std::invalid_argument("check or run/bench root archived-slices.f64");
}
#endif
