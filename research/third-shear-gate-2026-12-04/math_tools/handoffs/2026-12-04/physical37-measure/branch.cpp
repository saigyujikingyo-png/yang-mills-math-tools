// Same SU(2) action and endpoint integrals as the preceding Wilson experiments.
#define RECT_OBSERVER_LIBRARY
#include "../joint-rectangle/observer.cpp"
#include "../paired-prefix/field.hpp"

namespace branch37 {
constexpr int l=4, area=l*l, vol=l*area, half=3, width=2*half+1;
constexpr int arms=12, cuts=16, draws=8, ncols=22;
constexpr U64 outer_base=571930481627159ULL, arm_base=736412905381947ULL;
using Pair=std::array<double,2>;
using Sites=std::array<Pair,area>;
using Row=std::array<double,ncols>;

int mod(int x,int period) { return (x%period+period)%period; }

struct Plane {
    int a,b,z;
    std::array<std::array<int,area>,2> site{};
    std::array<int,area> along_a{},along_b{};
    Plane(int old,int normal=2):a((normal+1)%3),b((normal+2)%3),z(normal) {
        const std::array<int,3> stride={1,l,area};
        for(int i=0;i<area;++i) {
            const int x=i%l,y=i/l;
            for(int depth=0;depth<2;++depth)
                site[depth][i]=x*stride[a]+y*stride[b]+mod(old+1+depth,l)*stride[z];
            along_a[i]=(x+1)%l+l*y;
            along_b[i]=x+l*((y+1)%l);
        }
    }
};

// Coordinates are short/long rectangle half-traces, based at a common transverse site.
struct Endpoint { Sites raw{},integral{}; };
Endpoint read(const Geometry& g,const Lattice& box,const Field& f,int t,const Plane& plane) {
    using Tiles=std::array<rect::Tile,area>;
    std::array<Tiles,2> flat,vertical;
    std::array<std::array<Q,3>,vol> staples;
    auto edge=[t](int s,int d){return 4*(t*vol+s)+d+1;};
    for(int level=0;level<2;++level) for(int i:plane.site[level]) {
        for(int d:{plane.a,plane.b}) staples[i][d]=box.edge_staple(f,edge(i,d));
        if(level==0) staples[i][plane.z]=box.edge_staple(f,edge(i,plane.z));
    }
    auto tile=[&](int x,int a,int b) {
        const int a1=g.right[x][a],b1=g.right[x][b];
        return rect::tile({f[edge(x,a)],f[edge(a1,b)],f[edge(b1,a)],f[edge(x,b)]},
                          {staples[x][a],staples[a1][b],staples[b1][a],staples[x][b]});
    };
    for(int i=0;i<area;++i) {
        for(int d=0;d<2;++d) flat[d][i]=tile(plane.site[d][i],plane.a,plane.b);
        vertical[0][i]=tile(plane.site[0][i],plane.a,plane.z);
        vertical[1][i]=tile(plane.site[0][i],plane.b,plane.z);
    }
    Endpoint result;
    auto rectangle=[](const Tiles& squares,int i,int next,bool along_first,bool integrate) {
        const int left=along_first?1:2,right=along_first?3:0;
        const auto& lo=squares[i];const auto& hi=squares[next];
        return integrate?dot(lo.integrated[left],hi.integrated[right]):
                         dot(lo.detour[left],hi.detour[right]);
    };
    for(int i=0;i<area;++i) for(int integrated=0;integrated<2;++integrated) {
        const int ia=plane.along_a[i],ib=plane.along_b[i];
        Pair p{};
        for(int k=0;k<2;++k)
            p[k]=rectangle(flat[k],i,ia,true,integrated)-rectangle(flat[k],i,ib,false,integrated);
        const double short_rect=rectangle(vertical[0],i,ia,true,integrated)
                               -rectangle(vertical[1],i,ib,true,integrated);
        const double m=integrated?vertical[0][i].face4-vertical[1][i].face4:
                                  vertical[0][i].face-vertical[1][i].face;
        (integrated?result.integral:result.raw)[i]={p[1],short_rect-(p[0]+p[1])/2-(17./16)*m};
    }
    return result;
}

Pair sum_plane(const Sites& sites) {
    Pair p{};
    for(const auto& row:sites) for(int i=0;i<2;++i)p[i]+=row[i]/l;
    return p;
}
void gram(Row& dst,int offset,const Pair& a,const Pair& b,double weight) {
    dst[offset]+=weight*a[0]*b[0];
    dst[offset+1]+=weight*(a[0]*b[1]+a[1]*b[0])/2;
    dst[offset+2]+=weight*a[1]*b[1];
}

Field restrict_time(const Field& parent,int center) {
    Field slab(4*vol*width);
    for(int t=0;t<width;++t) {
        int original=mod(center-half+t,nt);
        std::copy_n(parent.begin()+4*vol*original,4*vol,slab.begin()+4*vol*t);
    }
    return slab;
}

std::vector<int> active_edges(int old) {
    std::vector<int> edges;
    for(int t=0;t<width;++t) for(int x=0;x<vol;++x) {
        const int e=4*(t*vol+x);
        if(t+1<width) edges.push_back(e);
        if(t>0 && t+1<width && (t!=half || x/area!=old))
            for(int d=1;d<=3;++d) edges.push_back(e+d);
    }
    return edges;
}

void reflect_edge(const Lattice& box,Field& f,int e) {
    auto h=box.edge_staple(f,e);
    const double norm2=dot(h,h);
    if(norm2==0) return;
    const double coeff=2*dot(h,f[e])/norm2;
    for(int i=0;i<4;++i) f[e][i]=coeff*h[i]-f[e][i];
}

void update(const Lattice& box,Field& f,const std::vector<int>& edges,Random& rng) {
    for(int e:edges) box.update_edge(f,e,beta,rng);
    for(auto it=edges.rbegin();it!=edges.rend();++it) reflect_edge(box,f,*it);
}

void support_audit(const Field& parent,const Field& branch,const std::vector<int>& edges) {
    std::vector<bool> dynamic(parent.size(),false);
    for(int e:edges) dynamic[e]=true;
    int changed=0;
    for(size_t e=0;e<parent.size();++e) {
        if(!dynamic[e] && branch[e]!=parent[e]) throw std::logic_error("frozen support changed");
        if(branch[e]!=parent[e])++changed;
    }
    if(changed!=static_cast<int>(edges.size()))throw std::logic_error("missing dynamic edge");
}

Row frame(const Geometry& g,const Lattice& slab,const Field& f,int id,int n) {
    Row r{};
    for(int cut=0;cut<cuts;++cut) {
        const int center=(id+n)%18+18*cut,old=(id+n+cut)%l;
        const Plane plane(old);
        const auto edges=active_edges(old);
        const Field start=restrict_time(f,center);
        const auto original=read(g,slab,start,half,plane);
        const Pair bare=sum_plane(original.raw),conditional=sum_plane(original.integral);
        gram(r,9,bare,bare,1./cuts);
        gram(r,12,conditional,conditional,1./cuts);
        for(int k=0;k<2;++k)r[15+k]+=bare[k]/cuts;
        std::array<Sites,arms> sites{};
        std::array<Pair,arms> planes{};
        for(int b=0;b<arms;++b) {
            const U64 index=((static_cast<U64>(id)*32+n)*cuts+cut)*arms+b;
            Random rng(mix(arm_base+index));
            Field y=start;
            for(int step=1;step<=22;++step) {
                update(slab,y,edges,rng);
                if(step>=8 && step%2==0) {
                    const auto values=read(g,slab,y,half,plane).integral;
                    for(int xy=0;xy<area;++xy)for(int k=0;k<2;++k)
                        sites[b][xy][k]+=values[xy][k]/draws;
                }
            }
            if(b==0 && n==0) support_audit(start,y,edges);
            planes[b]=sum_plane(sites[b]);
            gram(r,3,planes[b],planes[b],1./(arms*cuts));
            for(int k=0;k<2;++k)r[17+k]+=planes[b][k]/(arms*cuts);
        }
        const double weight=1./(arms*(arms-1)*cuts);
        for(int i=0;i<arms;++i)for(int j=0;j<arms;++j)if(i!=j) {
            gram(r,0,planes[i],planes[j],weight);
            for(int xy=0;xy<area;++xy)gram(r,6,sites[i][xy],sites[j][xy],weight/area);
        }
        // Explicit all-site expansion as an independent convention/normalization check.
        if(id==0 && n==0 && cut==0) {
            Row explicit_sites{},from_planes{};
            for(int x=0;x<area;++x)for(int y=0;y<area;++y)
                gram(explicit_sites,0,sites[0][x],sites[1][y],1./area);
            gram(from_planes,0,planes[0],planes[1],1.);
            for(int j=0;j<3;++j)if(std::abs(explicit_sites[j]-from_planes[j])>2e-14)
                throw std::logic_error("all-site cross product mismatch");
        }
    }
    r[19]=static_cast<double>(cuts*arms*draws);
    const auto digest=paired::field_id(f);r[20]=digest[0];r[21]=digest[1];
    return r;
}

void fixture() {
    Geometry g(l);Lattice full(l,nt,true),slab(l,width,false);
    Random rng(paired::outer_seed+paired::stream_offset(l,0));
    auto f=full.initialize(rng,false);
    for(int i=0;i<325;++i)full.sweep(f,beta,rng);
    for(int t:{0,11,nt-1})for(int old=0;old<l;++old) {
        Field s=restrict_time(f,t);
        const auto edges=active_edges(old);
        if(edges.size()!=1296)throw std::logic_error("wrong number of dynamic links");
        for(int e:edges) {
            const int global=4*vol*mod(e/(4*vol)+t-half,nt)+e%(4*vol);
            if(full.edge_staple(f,global)!=slab.edge_staple(s,e))
                throw std::logic_error("periodic and restricted conditionals differ");
        }
        for(int j=0;j<7;++j) {
            const int e=edges[182*j];auto u=s[e],h=slab.edge_staple(s,e);
            reflect_edge(slab,s,e);
            if(std::abs(dot(h,u)-dot(h,s[e]))>1e-13 ||std::abs(dot(s[e],s[e])-1)>1e-13)
                throw std::logic_error("microcanonical energy or norm changed");
            reflect_edge(slab,s,e);
            for(int a=0;a<4;++a)if(std::abs(s[e][a]-u[a])>1e-13)
                throw std::logic_error("microcanonical move is not involutive");
            s[e]=u;
        }
        update(slab,s,edges,rng);support_audit(restrict_time(f,t),s,edges);
    }
    Row check{};
    for(int t=0;t<nt;++t)for(int z=0;z<l;++z)for(int axis=0;axis<3;++axis) {
        const auto e=read(g,full,f,t,Plane(z,axis)); const auto w=sum_plane(e.raw);
        const auto qi=sum_plane(e.integral);
        gram(check,0,w,w,1./(nt*l*3));check[3]+=qi[0]*qi[0]/(nt*l*3);
    }
    const auto digest=paired::field_id(f);
    std::cout<<std::setprecision(17)<<digest[0]<<' '<<digest[1]<<' '<<check[0]<<' '<<check[2]<<' '<<check[3]<<'\n';
}
}

int main(int argc,char** argv) {
    using namespace branch37;
    if(argc==2 && std::string(argv[1])=="--fixture"){fixture();return 0;}
    if(argc!=3)return 2;
    const int id=std::stoi(argv[1]),n=std::stoi(argv[2]);
    if(!paired::admit(l,id,n))return 2;
    Geometry geom(l);Lattice full(l,nt,true),slab(l,width,false);
    Random rng(outer_base+paired::stream_offset(l,id));
    auto f=full.initialize(rng,id%2);
    for(int b=0;b<320;++b)full.sweep(f,beta,rng);
    for(int b=0;b<n;++b){
        for(int j=0;j<5;++j)full.sweep(f,beta,rng);
        const auto r=frame(geom,slab,f,id,b);
        std::cout.write(reinterpret_cast<const char*>(r.data()),sizeof(r));
    }
    return std::cout.good()?0:3;
}
