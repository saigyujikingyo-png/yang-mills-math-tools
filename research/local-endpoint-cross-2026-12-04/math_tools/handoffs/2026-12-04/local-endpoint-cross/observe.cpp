// Fixed local two-face and historical winding channels on the original periodic Wilson path.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

namespace local_endpoint {
using boundary::Field;
using boundary::Lattice;
using U64 = std::uint64_t;
constexpr int L=SIDE, N=288, V=L*L*L, sites=L*L, count=sites+1;
constexpr int h=TIME_STEP, centers=(h==1 ? 12 : 6), spacing=N/centers;
static_assert((h==1 || h==4) && 8*h<spacing);
constexpr int entries=13;
constexpr double beta=2.299188;
constexpr std::array<double,3> c={1./256,-44./256,1.};
using List=std::array<double,count>;
using Row=std::array<double,2+2*entries>;
int wrap(int t) {return (t+2*N)%N;}
U64 mix(U64 x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}

struct Geometry {
    std::array<std::array<int,3>,V> coord{},next{};
    Geometry() {
        for (int x=0;x<V;++x) {
            int stride=1;
            for (int d=0;d<3;++d) {
                coord[x][d]=x/stride%L;
                next[x][d]=x+stride*(coord[x][d]==L-1 ? 1-L : 1);
                stride*=L;
            }
        }
    }
};
const Geometry geom;

struct Cut {
    int n,z,a,b;
    std::array<int,sites> bases{},inner{};
    Cut(int normal,int plane):n(normal),z(plane),a((n+1)%3),b((n+2)%3) {
        int i=0;
        for (int x=0;x<V;++x) if (geom.coord[x][n]==z) {
            bases[i]=x;
            inner[i++]=geom.next[x][n];
        }
    }
};
struct Features {List m{},g{},even{},old{};};
Features read(const Field& field,int t,const Cut& cut,bool full) {
    auto link=[&](int x,int d)->const Q& {return field[4*(wrap(t)*V+x)+1+d];};
    auto face=[&](int x,int a,int b) {
        return dot(mul(link(x,a),link(geom.next[x][a],b)),mul(link(x,b),link(geom.next[x][b],a)));
    };
    Features s;
    std::array<double,V> ap{},bp{};
    for (int x=0;x<V;++x) {
        ap[x]=face(x,cut.a,cut.n);
        bp[x]=face(x,cut.b,cut.n);
        s.m[sites]+=ap[x]-bp[x];
    }
    s.m[sites]/=std::sqrt(V);
    for (int i=0;i<sites;++i) s.m[i]=ap[cut.inner[i]]-bp[cut.inner[i]];
    if (!full) return s;
    std::array<std::array<double,V>,2> line{};
    int slot=0;
    for (int d:{cut.a,cut.b}) {
        for (int base=0;base<V;++base) if (geom.coord[base][d]==0) {
            if (geom.coord[base][cut.n]!=cut.z && geom.coord[base][cut.n]!=(cut.z+1)%L) continue;
            Q u=identity;
            int x=base;
            for (int j=0;j<L;++j,x=geom.next[x][d]) u=mul(u,link(x,d));
            for (int j=0;j<L;++j,x=geom.next[x][d]) line[slot][x]=u[0];
        }
        ++slot;
    }
    double q=0,h=0;
    for (int i=0;i<sites;++i) {
        const int o=cut.bases[i], y=cut.inner[i];
        s.g[i]=(1-ap[y])*(1-ap[geom.next[y][cut.b]])-(1-bp[y])*(1-bp[geom.next[y][cut.a]]);
        s.even[i]=(ap[y]+bp[y])/2;
        s.old[i]=face(geom.next[o][cut.a],cut.a,cut.b)-face(geom.next[o][cut.b],cut.a,cut.b);
        s.even[sites]+=s.even[i]/sites;
        q+=(line[0][o]*line[0][y]-line[1][o]*line[1][y])/L;
        h+=(line[0][o]*line[0][geom.next[o][cut.b]]-line[1][o]*line[1][geom.next[o][cut.a]])/L;
    }
    s.g[sites]=q-h/2;
    s.old[sites]=h;
    return s;
}

void restore(Field& f,const Field& parent,int lo,int width) {
    for (int j=0;j<=width;++j) {
        const int start=4*V*wrap(lo+j);
        std::copy_n(parent.begin()+start,4*V,f.begin()+start);
    }
}
void sweep(const Lattice& box,Field& f,int lo,int width,const Cut& cut,int pin,Random& rng) {
    for (int j=0;j<width;++j) {
        const int t=wrap(lo+j);
        for (int x=0;x<V;++x) {
            const int e=4*(V*t+x);
            box.update_edge(f,e,beta,rng);
            if (j && !(t==pin && geom.coord[x][cut.n]==cut.z))
                for (int d=1;d<=3;++d) box.update_edge(f,e+d,beta,rng);
        }
    }
}

List arm(const Field& f,int t,int sign,const Cut& cut) {
    List v{};
    for (int j=1;j<=3;++j) {
        auto obs=read(f,t+sign*j*h,cut,false);
        for (int i=0;i<count;++i) v[i]+=c[j-1]*obs.m[i];
    }
    return v;
}
template<class Observe>
void sample(const Lattice& box,Field& f,const Field& parent,int lo,int width,const Cut& cut,
            int pin,U64 key,Observe record) {
    restore(f,parent,lo,width);
    Random rng(key);
    for (int j=1;j<=12;++j) {
        sweep(box,f,lo,width,cut,pin,rng);
        if (j%4==0) record();
    }
}

struct Branch {List plus{},minus{},g{},one{},oldf{},oldg{};};
Branch branch(const Lattice& box,Field& f,const Field& parent,int t,const Cut& cut,
              const Features& left,U64 key) {
    Branch out;
    for (int sign:{-1,1}) {
        List& result=sign==1 ? out.plus : out.minus;
        sample(box,f,parent,t+(sign==1?0:-4*h),4*h,cut,-1,mix(key+(sign==1?0:1)),[&](){
            const auto v=arm(f,t,sign,cut);
            for (int i=0;i<count;++i) result[i]+=v[i]/3;
        });
    }
    sample(box,f,parent,t-h,2*h,cut,-1,mix(key+2),[&](){
        const auto v=read(f,t,cut,true);
        for (int i=0;i<count;++i) out.g[i]+=v.g[i]/3;
    });
    sample(box,f,parent,t-h,4*h,cut,-1,mix(key+3),[&](){
        const auto center=read(f,t,cut,true),right=read(f,t+h,cut,true);
        for (int i=0;i<count;++i) out.one[i]+=(center.g[i]-(left.g[i]+right.g[i])/8)/3;
    });
    sample(box,f,parent,t-4*h,8*h,cut,wrap(t),mix(key+4),[&](){
        const auto plus=arm(f,t,1,cut),minus=arm(f,t,-1,cut),g=read(f,t,cut,true).g;
        for (int i=0;i<count;++i) {
            out.oldf[i]+=(plus[i]+minus[i])/6;
            out.oldg[i]+=g[i]/3;
        }
    });
    return out;
}

Row frame(const Lattice& box,const Field& parent,int ch,int frame_index,U64 seed) {
    Row row{};
    const auto id=paired::field_id(parent);
    row[0]=id[0]; row[1]=id[1];
    Field scratch=parent;
    for (int j=0;j<centers;++j) {
        const int t=(ch+frame_index)%spacing+spacing*j;
        const Cut cut((ch+frame_index+j)%3,(ch+2*frame_index+j)%L);
        const auto left=read(parent,t-h,cut,true),right=read(parent,t+h,cut,true),
                   center=read(parent,t,cut,true);
        const auto lp=arm(parent,t,1,cut),lm=arm(parent,t,-1,cut);
        const auto a=branch(box,scratch,parent,t,cut,left,mix(seed+2*j));
        const auto b=branch(box,scratch,parent,t,cut,left,mix(seed+2*j+1));
        for (int i=0;i<count;++i) {
            const double ctl=(left.g[i]+right.g[i])/8;
            const double fa=(a.plus[i]+a.minus[i])/2, fb=(b.plus[i]+b.minus[i])/2;
            const double ga=a.g[i]-ctl,gb=b.g[i]-ctl;
            const double ml=i==sites ? left.g[i] : left.m[i];
            const double mr=i==sites ? right.g[i] : right.m[i];
            const double w=(ml*(right.even[i]-.6)+mr*(left.even[i]-.6))/4;
            const double H=center.old[i];
            const std::array<double,entries> items={
                (fa*gb+fb*ga)/2,(a.plus[i]-a.minus[i])*(b.plus[i]-b.minus[i])/4,
                (a.plus[i]*b.minus[i]+a.minus[i]*b.plus[i])/2,ga*gb,(ga-w)*(gb-w),
                a.one[i]*b.one[i],2*(center.g[i]-ctl)*w-w*w,a.oldf[i]*b.oldf[i],
                (a.oldf[i]*b.oldg[i]+b.oldf[i]*a.oldg[i])/2,a.oldg[i]*b.oldg[i],
                (lp[i]+lm[i])*H/2,center.g[i]*H,H*H};
            const int offset=2+(i==sites ? entries : 0);
            const double scale=1./(centers*(i==sites?1:sites));
            for (int k=0;k<entries;++k) row[offset+k]+=scale*items[k];
        }
    }
    return row;
}

void fixtures() {
    Lattice box(L,N,true);
    Random rng(4618591);
    const auto root=box.initialize(rng,true);
    auto changed=root;
    const Cut cut(2,1);
    const int t=1;
    auto before=read(root,t,cut,true);
    sweep(box,changed,t-4*h,8*h,cut,t,rng);
    for (int x=0;x<V;++x) for (int d=1;d<=3;++d) {
        if (geom.coord[x][cut.n]==cut.z && changed[4*(t*V+x)+d]!=root[4*(t*V+x)+d])
            throw std::logic_error("old plane moved");
        for (int end:{wrap(t-4*h),wrap(t+4*h)})
            if (changed[4*(end*V+x)+d]!=root[4*(end*V+x)+d]) throw std::logic_error("endpoint moved");
    }
    auto held=read(changed,t,cut,true);
    if (held.old!=before.old) throw std::logic_error("old oriented signal moved");
    std::vector<Q> gauge(N*V);
    for (auto& x:gauge) x=rng.haar();
    for(int ti=0;ti<N;++ti) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
        const int y=d?ti*V+geom.next[x][d-1]:wrap(ti+1)*V+x;
        const int e=4*(ti*V+x)+d;
        changed[e]=mul(mul(gauge[ti*V+x],root[e]),inverse(gauge[y]));
    }
    const auto after=read(changed,t,cut,true);
    for (int i=0;i<count;++i)
        if(std::abs(before.m[i]-after.m[i])+std::abs(before.g[i]-after.g[i])+
           std::abs(before.old[i]-after.old[i])+std::abs(before.even[i]-after.even[i])>1e-11)
            throw std::logic_error("gauge dependence");
    // x/y exchange transports both the old layer and the probes.
    auto reflect=[](int x){return geom.coord[x][1]+L*geom.coord[x][0]+L*L*geom.coord[x][2];};
    for(int x=0;x<V;++x) for(int d=0;d<3;++d)
        changed[4*(t*V+reflect(x))+1+(d==2 ? 2 : 1-d)]=root[4*(t*V+x)+1+d];
    const auto mirrored=read(changed,t,cut,true);
    for(int i=0;i<count;++i) {
        int j=i==sites?sites:(i%L)*L+i/L;
        if(std::abs(before.m[i]+mirrored.m[j])+std::abs(before.g[i]+mirrored.g[j])+
           std::abs(before.old[i]+mirrored.old[j])+std::abs(before.even[i]-mirrored.even[j])>1e-11)
            throw std::logic_error("transverse swap sign");
    }
}
}
#ifndef LOCAL_ENDPOINT_NO_MAIN
int main(int argc,char** argv) {
    using namespace local_endpoint;
    if (argc==2 && std::string(argv[1])=="--fixture") {fixtures();return 0;}
    if (argc!=7) return 2;
    const int ch=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    const U64 offset=paired::stream_offset(L,ch),inner=std::stoull(argv[6])+offset;
    Random rng(std::stoull(argv[5])+offset);
    Lattice box(L,N,true);
    auto f=box.initialize(rng,ch%2);
    for(int j=0;j<warm;++j) box.sweep(f,beta,rng);
    for(int k=0;k<frames;++k) {
        for(int j=0;j<stride;++j) box.sweep(f,beta,rng);
        const auto result=frame(box,f,ch,k,inner+10000ULL*k);
        std::cout.write(reinterpret_cast<const char*>(result.data()),sizeof(result));
    }
    return std::cout.good()?0:3;
}
#endif
