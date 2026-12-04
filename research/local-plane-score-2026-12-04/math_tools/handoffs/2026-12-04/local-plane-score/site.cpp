// Retain matching tangent coordinates on two conditionally independent sweeps.
#define LOCAL_PLANE_SCORE_NO_MAIN
#include "observe.cpp"

namespace {
using Words=std::array<double,2>;
using Gram=std::array<double,3>;
Words read_site(const Geometry& geo,const Field& f,int t,int x) {
    int y=geo.next[x][2],z=geo.next[y][2];
    return {(geo.face(f,t,y,0,2)-geo.face(f,t,y,1,2))/2,
            (geo.rect(f,t,y,0,1)*geo.rect(f,t,z,0,1)-geo.rect(f,t,y,1,0)*geo.rect(f,t,z,1,0))/2};
}
Gram cross(const Words& a,const Words& b) {
    return {a[0]*b[0],(a[0]*b[1]+a[1]*b[0])/2,a[1]*b[1]};
}
template<size_t N> void add(std::array<double,N>& dest,const std::array<double,N>& row,double weight) {
    for(size_t i=0;i<N;++i) dest[i]+=weight*row[i];
}
std::vector<Words> site_arm(const Geometry& geo,const Lattice& box,const Field& f,
                            int t,int z,U64 seed) {
    Field work=f;
    Random rng(seed);
    std::vector<Words> out(geo.area);
    for(int j=1;j<=8;++j) {
        geo.sweep_slab(box,work,t,z,rng);
        if(j<4 || j%2) continue;
        for(int a=0;a<geo.area;++a) add(out[a],read_site(geo,work,t,z*geo.area+a),1./3);
    }
    geo.check_pins(f,work,t,z);
    return out;
}
void site_frame(const Geometry& geo,const Lattice& box,const Field& f,int ch,int fr) {
    emit(paired::field_id(f));
    Gram cost{};
    for(int t=0;t<period;++t) for(int x=0;x<geo.v;++x) {
        auto g=read_site(geo,f,t,x);
        add(cost,cross(g,g),1./(period*geo.v));
    }
    emit(cost);
    for(int i=0;i<4;++i) {
        int t=(ch+fr)%72+72*i,z=(ch+2*fr+i)%geo.l;
        U64 seed=138594107316721ULL+paired::stream_offset(geo.l,ch)+1000*fr+2*i;
        auto a=site_arm(geo,box,f,t,z,mix(seed));
        auto b=site_arm(geo,box,f,t,z,mix(seed+1));
        Gram same_site{};Words abar{},bbar{};
        for(int x=0;x<geo.area;++x) {
            add(same_site,cross(a[x],b[x]),1./geo.area);
            add(abar,a[x],1./geo.area);add(bbar,b[x],1./geo.area);
        }
        emit(same_site);emit(cross(abar,bbar));
    }
}
void site_check() {
    Random rng(915161);
    for(int l:{4,6}){
        Geometry geo(l);Lattice box(l,period,true);auto f=box.initialize(rng,true);
        for(int z=0;z<l;++z) {
            auto reference=geo.plane(f,0,z);
            Words avg{};Gram g{};
            for(int j=0;j<geo.area;++j) {
                auto row=read_site(geo,f,0,z*geo.area+j);
                add(avg,row,1./geo.area);add(g,cross(row,row),1./geo.area);
            }
            for(int i=0;i<2;++i) if(std::abs(avg[i]-reference[i])>2e-14)
                throw std::logic_error("wrong site mean");
            for(int i=0;i<3;++i) if(std::abs(g[i]-reference[4+i])>2e-14)
                throw std::logic_error("wrong contact Gram");
            if(g[0]<=avg[0]*avg[0]) throw std::logic_error("same-coordinate test lost fluctuations");
        }
    }
}
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--fixture") {site_check();return 0;}
    if(argc!=6) return 2;
    int l=std::stoi(argv[1]),ch=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),frames=std::stoi(argv[5]);
    if((l!=4 && l!=6) || ch<0 || ch>=16 || warm<0 || stride<1 || frames<1) return 2;
    Geometry geo(l);Lattice box(l,period,true);
    Random rng(1694361050279131ULL+paired::stream_offset(l,ch));
    auto f=box.initialize(rng,ch%2);
    for(int i=0;i<warm;++i) box.sweep(f,beta,rng);
    for(int fr=0;fr<frames;++fr) {
        for(int i=0;i<stride;++i) box.sweep(f,beta,rng);
        site_frame(geo,box,f,ch,fr);
    }
    return std::cout.good()?0:3;
}
