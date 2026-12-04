#define PREFIX34_LIBRARY
#include "observe.cpp"

namespace plane34 {
using namespace prefix34;
using Extended=std::array<double,29>;

bool selected(const Geometry& g,int x) {
    return ((x%g.l)+(x/g.l)%g.l)%2==0;
}

// On an odd-origin face the selected z link is its second, forward edge.
double neighbor_face(const Geometry& g,const Lattice& box,const Field& f,int t,int x,int a,
                     bool audit=false) {
    const Q& start=f[spatial_edge(g,t,x,a)];
    const Q& zlink=f[spatial_edge(g,t,x,2)];
    const Q& far=f[spatial_edge(g,t,g.right[x][2],a)];
    const int e=spatial_edge(g,t,g.right[x][a],2);
    Q dc=mul(zlink,far), grad=mul(inverse(start),dc);
    if(audit && std::abs(dot(f[e],grad)-dot(mul(start,f[e]),dc))>1e-13)
        throw std::logic_error("neighbor gradient does not recover original face");
    auto h=staple(box,f,e);
    return h.scale*dot(h.h,grad);
}

double color_read(const Geometry& g,const Lattice& box,const Field& f,int t,int x,bool audit=false) {
    if(selected(g,x)) return one_link(g,f,t,x,staple(box,f,spatial_edge(g,t,x,2)));
    return neighbor_face(g,box,f,t,x,0,audit)-neighbor_face(g,box,f,t,x,1,audit);
}

struct Colored {
    std::vector<double> sites,planes,shared;
    Colored(const Geometry& g,const Lattice& box,const Field& f,const std::vector<Cut>& cuts) {
        shared=endpoints(g,box,f,cuts);
        size_t i=0;
        for(auto cut:cuts) {
            double sum=0;
            for(int xy=0;xy<g.l*g.l;++xy,++i) {
                int x=cut.z*g.l*g.l+xy;
                double y=selected(g,x)?shared[i]:color_read(g,box,f,cut.time,x);
                sites.push_back(y);sum+=y;
            }
            planes.push_back(sum/g.l);
        }
    }
};

Extended measure_plane(const Geometry& g,const Lattice& box,const Field& f,int id,int frame,U64 seed) {
    const int l=g.l, area=l*l;
    LocalReads o(g,box,f);
    std::vector<double> planes(nt*l),four(nt*l),color(nt*l),m(nt),d(nt);
    Extended r{};
    for(int t=0;t<nt;++t) for(int x=0;x<g.v;++x) {
        const int i=t*g.v+x,z=x/area,j=t*l+z;
        const double c=selected(g,x)?o.one[i]:color_read(g,box,f,t,x);
        planes[j]+=o.raw[i]/l;four[j]+=o.four[i]/l;color[j]+=c/l;
        m[t]+=o.raw[i]/g.root;d[t]+=o.four[i]/g.root;
        const int hi=wrap(t+1,nt)*g.v+x,lo=wrap(t-1,nt)*g.v+x;
        r[18]+=o.raw[i]*o.raw[i]/(nt*g.v);
        r[19]+=o.raw[i]*(o.four[hi]+o.four[lo])/(2*nt*g.v);
        r[20]+=o.four[hi]*o.four[lo]/(nt*g.v);
        r[24]+=c*c/(nt*g.v);
    }
    for(int t=0;t<nt;++t) {
        const int plus=wrap(t+1,nt),minus=wrap(t-1,nt);
        r[2]+=d[plus]*d[minus]/nt;
        r[5]+=m[plus]*m[minus]/nt;
        r[28]+=m[t]*(d[plus]+d[minus])/(2*nt*std::sqrt(l));
        double normalized=0;
        for(int z=0;z<l;++z) {
            int i=t*l+z;
            r[0]+=planes[i]*planes[i]/(l*nt);
            r[1]+=planes[i]*(d[plus]+d[minus])/(2*l*nt);
            r[3]+=color[i]*color[i]/(l*nt);
            r[4]+=planes[i]*(m[plus]+m[minus])/(2*l*nt);
            r[6]+=planes[i]*color[i]/(l*nt);
            r[7]+=planes[i]/(l*nt);
            r[8]+=four[i]/(l*nt);
            r[9]+=color[i]/(l*nt);
            normalized+=planes[i]/std::sqrt(l);
        }
        if(std::abs(normalized-m[t])>3e-13) throw std::logic_error("plane-to-full normalization");
    }
    auto cuts=positions(l,id,frame);
    for(auto cut:cuts) {
        const int i=cut.time*l+cut.z;
        r[10]+=planes[i]*planes[i]/cuts.size();
        r[11]+=color[i]*color[i]/cuts.size();
    }
    using Reads=std::array<std::array<std::vector<double>,branches>,3>;
    Reads ps,ss,anchor;
    for(int mode=0;mode<2;++mode) for(int b=0;b<branches;++b) {
        Random rng(mix(seed+10000ULL*frame+16*mode+b));
        Field y=f;
        for(int j=0;j<2;++j) sweep(g,box,y,cuts,mode==1,rng);
        auto record=[&](int k) {
            Colored c(g,box,y,cuts);
            ps[k][b]=std::move(c.planes);
            ss[k][b]=std::move(c.sites);
            anchor[k][b]=std::move(c.shared);
        };
        if(mode==0) record(0);
        for(int j=0;j<2;++j) sweep(g,box,y,cuts,false,rng);
        record(1+mode);
    }
    for(int j=0;j<3;++j) {
        auto p=pairs(ps[j]);
        r[12+j]=p[0];r[15+j]=p[1];
        r[21+j]=pairs(anchor[j])[0];
        r[25+j]=pairs(ss[j])[0];
        if(id==0 && frame==0) {
            double direct=0,by_plane=0;
            for(int b=0;b<branches;++b) for(int a=0;a<b;++a) {
                by_plane+=ps[j][a][0]*ps[j][b][0];
                for(int x=0;x<area;++x) for(int y=0;y<area;++y)
                    direct+=ss[j][a][x]*ss[j][b][y]/area;
            }
            if(std::abs(direct-by_plane)>3e-13)
                throw std::logic_error("plane product disagrees with all pairs of source sites");
        }
    }
    return r;
}

void test_color() {
    for(int l:{4,6}) {
        Geometry g(l);Lattice box(l,nt,true);Random rng(743169);
        Field f=box.initialize(rng,true),changed=f,averaged=f;
        int t=2,z=1;
        for(int xy=0;xy<l*l;++xy) {
            const int x=z*l*l+xy;
            for(int a=0;a<2;++a) if(selected(g,x)==selected(g,g.right[x][a]))
                throw std::logic_error("two or zero selected links in a face");
            if(selected(g,x)) {
                const int e=spatial_edge(g,t,x,2);
                changed[e]=rng.haar();
                const Q h=box.edge_staple(f,e);
                const double norm=std::sqrt(dot(h,h));
                const double coeff=norm==0?beta*.25:std::cyl_bessel_i(2.,beta*norm)
                                    /(norm*std::cyl_bessel_i(1.,beta*norm));
                for(int a=0;a<4;++a) averaged[e][a]=coeff*h[a];
            }
        }
        for(int xy=0;xy<l*l;++xy) {
            const int x=z*l*l+xy;
            if(std::abs(color_read(g,box,f,t,x,true)-color_read(g,box,changed,t,x,true))>2e-13)
                throw std::logic_error("whole-color projection depends on a released link");
            double direct=0;
            for(int a=0;a<2;++a) {
                Q left=mul(averaged[spatial_edge(g,t,x,a)],
                           averaged[spatial_edge(g,t,g.right[x][a],2)]);
                Q right=mul(averaged[spatial_edge(g,t,x,2)],
                            averaged[spatial_edge(g,t,g.right[x][2],a)]);
                direct+=(a==0?1.:-1.)*dot(left,right);
            }
            if(std::abs(color_read(g,box,f,t,x,true)-direct)>2e-13)
                throw std::logic_error("color projection disagrees with simultaneous Bessel substitution");
        }
    }
}
}

int main(int argc,char** argv) {
    using namespace plane34;
    if(argc==2 && std::string(argv[1])=="--check") {test_color();return 0;}
    if(argc!=8) return 2;
    int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    if((l!=4 && l!=6)||id<0||frames<1||warm<0||stride<0) return 3;
    const U64 shift=1000000007ULL*l+1000003ULL*id;
    Random rng(std::stoull(argv[6])+shift);
    Geometry g(l);Lattice box(l,nt,true);
    Field f=box.initialize(rng,id%2);
    for(int j=0;j<warm;++j) box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j) {
        for(int i=0;i<stride;++i) box.sweep(f,beta,rng);
        local::emit(measure_plane(g,box,f,id,j,std::stoull(argv[7])+shift));
    }
    return std::cout.good()?0:4;
}
