// Original Wilson chain and pinned one- and four-link integrators.
#define TEST_PLATE
#include "arms.cpp"
#include "magnetic-words.hpp"

namespace prefix34 {
constexpr int spacing=6, branches=4;
using Row=std::array<double,18>;
using Triple=std::array<double,3>;
int wrap(int v,int n) { return (v+n)%n; }
int spatial_edge(const Geometry& g,int t,int site,int axis) {
    return 4*(t*g.v+site)+1+axis;
}

Q gradient(const Geometry& g,const Field& f,int t,int x,int a) {
    int x_a=g.right[x][a],x_z=g.right[x][2];
    Q ab=mul(f[spatial_edge(g,t,x,a)],f[spatial_edge(g,t,x_a,2)]);
    return mul(ab,inverse(f[spatial_edge(g,t,x_z,a)]));
}

double one_link(const Geometry& g,const Field& f,int t,int x,const local::Link& tab) {
    Q grad=minus(gradient(g,f,t,x,0),gradient(g,f,t,x,1));
    return tab.scale*dot(tab.h,grad);
}

local::Link staple(const Lattice& box,const Field& f,int link) {
    Q h=box.edge_staple(f,link);
    return {h,local::single(beta*beta*dot(h,h))};
}

Three read_face(const Geometry& g,const Field& f,const std::vector<local::Link>& tabs,
                int t,int x,int a) {
    return local::read(f,tabs,spatial_edge(g,t,x,a),spatial_edge(g,t,g.right[x][a],2),
                       spatial_edge(g,t,x,2),spatial_edge(g,t,g.right[x][2],a));
}

struct LocalReads {
    std::vector<double> raw,four,one;
    LocalReads(const Geometry& g,const Lattice& box,const Field& f):
        raw(nt*g.v),four(raw.size()),one(raw.size()) {
        std::vector<local::Link> tabs(f.size());
        for(int k=0;k<nt*g.v;++k)
            for(int a=1;a<=3;++a) tabs[4*k+a]=staple(box,f,4*k+a);
        for(int t=0;t<nt;++t) for(int x=0;x<g.v;++x) {
            const int site=t*g.v+x,edge=4*site+3;
            auto xz=read_face(g,f,tabs,t,x,0), yz=read_face(g,f,tabs,t,x,1);
            raw[site]=xz[0]-yz[0]; four[site]=xz[2]-yz[2];
            one[site]=one_link(g,f,t,x,tabs[edge]);
        }
    }
};

struct Cut {
    int time,z;
};

std::vector<Cut> positions(int side,int id,int frame) {
    std::vector<Cut> cuts;
    for(int j=0;j<nt/spacing;++j)
        cuts.push_back({(id+frame)%spacing+spacing*j,(id+frame+j)%side});
    return cuts;
}

void sweep(const Geometry& g,const Lattice& box,Field& f,const std::vector<Cut>& cuts,
           bool thick,Random& rng) {
    const int width=thick?1:0;
    const int plane=g.l*g.l;
    for(auto cut:cuts)
        for(int dt=-width;dt<=width;++dt) {
            const int t=wrap(cut.time+dt,nt);
            // Every positive link is assigned by its starting site.
            for(int x=0;x<g.v;++x) {
                const int z=x/plane;
                if(z!=cut.z && z!=(cut.z+1)%g.l) continue;
                const int base=4*(t*g.v+x);
                if(thick && dt<1) box.update_edge(f,base,beta,rng);
                for(int a=1;a<=3;++a) box.update_edge(f,base+a,beta,rng);
            }
        }
}

std::vector<double> endpoints(const Geometry& g,const Lattice& box,const Field& f,
                              const std::vector<Cut>& cuts) {
    std::vector<double> values;
    for(auto cut:cuts) for(int i=0;i<g.l*g.l;++i) {
        int x=cut.z*g.l*g.l+i;
        auto link=staple(box,f,spatial_edge(g,cut.time,x,2));
        values.push_back(one_link(g,f,cut.time,x,link));
    }
    return values;
}

// The support test includes the old layer on each wall of every tested cut.
void check_support(const Geometry& g,const Field& start,const Field& next,
                   const std::vector<Cut>& cuts,bool thick) {
    std::vector<bool> allowed(start.size(),false);
    for(auto cut:cuts) for(int dt=-(int)thick;dt<=(int)thick;++dt) {
        const int t=wrap(cut.time+dt,nt);
        for(int x=0;x<g.v;++x) {
            int z=x/(g.l*g.l);
            if(z!=cut.z && z!=(cut.z+1)%g.l) continue;
            for(int a=(thick && dt<1 ? 0 : 1);a<4;++a) allowed[4*(t*g.v+x)+a]=true;
        }
    }
    for(size_t e=0;e<allowed.size();++e)
        if(!allowed[e] && start[e]!=next[e]) throw std::logic_error("outside support changed");
}

// H is a two-branch product conditional on the same original field.
std::array<double,2> pairs(const std::array<std::vector<double>,branches>& values) {
    const auto n=values[0].size();
    std::array<double,2> out{};
    for(size_t i=0;i<n;++i)
        for(int a=0;a<branches;++a) {
            out[1]+=values[a][i]*values[a][i]/(n*branches);
            for(int b=0;b<a;++b)
                out[0]+=2*values[a][i]*values[b][i]/(n*branches*(branches-1));
        }
    return out;
}

Row observe(const Geometry& g,const Lattice& box,const Field& f,int id,int frame,U64 seed,
            const LocalReads& o) {
    Row row{};
    int n=nt*g.v;
    for(int t=0;t<nt;++t) for(int x=0;x<g.v;++x) {
        int i=t*g.v+x,p=wrap(t+1,nt)*g.v+x,m=wrap(t-1,nt)*g.v+x;
        row[0]+=o.raw[i]*o.raw[i]/n;
        row[1]+=o.raw[i]*(o.four[p]+o.four[m])/(2*n);
        row[2]+=o.four[m]*o.four[p]/n;
        row[3]+=o.one[i]*o.one[i]/n;
        row[4]+=o.raw[i]*(o.raw[p]+o.raw[m])/(2*n);
        row[5]+=o.raw[m]*o.raw[p]/n;
        row[6]+=o.raw[i]*o.one[i]/n;
        row[7]+=o.raw[i]/n;
        row[8]+=o.four[i]/n;
        row[9]+=o.one[i]/n;
    }
    auto cuts=positions(g.l,id,frame);
    const int count=cuts.size()*g.l*g.l;
    for(auto cut:cuts) for(int xy=0;xy<g.l*g.l;++xy) {
        const int i=cut.time*g.v+cut.z*g.l*g.l+xy;
        row[10]+=o.raw[i]*o.raw[i]/count;
        row[11]+=o.one[i]*o.one[i]/count;
    }
    std::array<std::array<std::vector<double>,branches>,3> output;
    for(int mode=0;mode<2;++mode) for(int b=0;b<branches;++b) {
        Random rng(mix(seed+10000ULL*frame+16*mode+b));
        Field y=f;
        for(int s=0;s<2;++s) sweep(g,box,y,cuts,mode==1,rng);
        if(mode==0) output[0][b]=endpoints(g,box,y,cuts);
        for(int s=0;s<2;++s) sweep(g,box,y,cuts,false,rng);
        output[1+mode][b]=endpoints(g,box,y,cuts);
        if(frame==0 && b==0) check_support(g,f,y,cuts,mode==1);
    }
    for(int k=0;k<3;++k) {
        auto p=pairs(output[k]);
        row[12+k]=p[0];row[15+k]=p[1];
    }
    return row;
}

std::array<double,4> anchor(const Geometry& g,const Field& f,const LocalReads& local) {
    std::vector<Three> words;
    for(int t=0;t<nt;++t) {
        words.push_back(spatial_words(g,f,t).magnetic);
        double sum=0;
        for(int x=0;x<g.v;++x) sum+=local.raw[t*g.v+x];
        if(std::abs(sum/g.root-words.back()[0])>2e-13)
            throw std::logic_error("local shear does not sum to the original shear");
    }
    std::array<double,4> y{};
    for(int k=0;k<3;++k) {
        double susceptibility=0;
        for(int t=0;t<nt;++t) {
            susceptibility+=words[t][k];
            for(int lag=0;lag<=2;++lag)
                y[lag+(lag>0)]+=words[t][k]*words[wrap(t+lag,nt)][k]/(3*nt);
        }
        y[1]+=susceptibility*susceptibility/(3*nt);
    }
    for(double& x:y) x*=beta*beta;
    return y;
}

void test_geometry() {
    Geometry g(4);
    Lattice box(g.l,nt,true);
    Random rng(10337619);
    Field f=box.initialize(rng,true),rotated=f;
    const int t=2,x=13,e=spatial_edge(g,t,x,2);
    auto read=[&](const Field& y) {return one_link(g,y,t,x,staple(box,y,e));};
    const double before=read(f);
    std::vector<Q> h(nt*g.v);
    for(auto& q:h) q=rng.haar();
    for(int ti=0;ti<nt;++ti) for(int site=0;site<g.v;++site) for(int a=0;a<4;++a) {
        const int k=ti*g.v+site, next=a==0?wrap(ti+1,nt)*g.v+site:ti*g.v+g.right[site][a-1];
        rotated[4*k+a]=mul(mul(h[k],f[4*k+a]),inverse(h[next]));
    }
    if(std::abs(before-read(rotated))>2e-12) throw std::logic_error("gauge rotation");
    f[e]=rng.haar();
    if(std::abs(before-read(f))>2e-13) throw std::logic_error("released edge dependence");
    const auto cuts=positions(4,0,0);
    Field many=f,one=f;
    Random r1(23145),r2(23145);
    sweep(g,box,many,cuts,true,r1);
    sweep(g,box,one,{cuts[0]},true,r2);
    if(endpoints(g,box,many,{cuts[0]})!=endpoints(g,box,one,{cuts[0]}))
        throw std::logic_error("neighboring cut influenced first tube");
    check_support(g,f,many,cuts,true);
}
}

#ifndef PREFIX34_LIBRARY
int main(int argc,char** argv) {
    using namespace prefix34;
    if(argc==2 && std::string(argv[1])=="--check") { test_geometry();return 0; }
    if(argc!=9) return 2;
    int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    const bool historical=std::stoi(argv[8])!=0;
    if((l!=4 && l!=6)||id<0||frames<1||warm<0||stride<0) return 3;
    const U64 shift=1000000007ULL*l+1000003ULL*id;
    Random rng(std::stoull(argv[6])+shift);
    Geometry g(l); Lattice box(l,nt,true);
    Field f=box.initialize(rng,id%2);
    for(int i=0;i<warm;++i) box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j) {
        for(int i=0;i<stride;++i) box.sweep(f,beta,rng);
        LocalReads reads(g,box,f);
        if(historical) local::emit(anchor(g,f,reads));
        else local::emit(observe(g,box,f,id,j,std::stoull(argv[7])+shift,reads));
    }
    return std::cout.good()?0:4;
}
#endif
