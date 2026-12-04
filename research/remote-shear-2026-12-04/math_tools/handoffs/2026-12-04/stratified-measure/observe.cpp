// The original Wilson field, conditional integrals, and old-preserving slab kernel.
#include "magnetic-lib.hpp"

namespace stratified {
using namespace magnetic37;
constexpr int cut_count=4, arm_count=4, global_size=40, cut_size=28;
constexpr double midpoint=3./5;
using Frame=std::array<double,global_size+cut_count*cut_size+2>;
using Levels=std::array<double,2>;  // bare, exact conditional integral (upstream truncation)
using ReadPair=std::array<Levels,2>; // B,M

struct Patch {
    double tangential_trace=0;
    Levels tangent{}, short_normal{}, magnetic{};
};
struct Slice {
    std::array<std::array<Patch,l>,3> plane{};
    std::array<Levels,3> volume_magnetic{};
};
using Circle=std::array<Slice,nt>;

double old_trace_from_links(const Geometry& g,const Field& field,int t,int normal,int layer) {
    const int a=(normal+1)%3,b=(normal+2)%3;
    const int stride=std::array<int,3>{1,l,area}[normal];
    auto link=[&](int x,int axis)->const Q& {return field[4*(t*vol+x)+axis+1];};
    double total=0;
    for(int x=0;x<vol;++x)if((x/stride)%l==layer) {
        const auto forward=mul(link(x,a),link(g.right[x][a],b));
        const auto other=mul(link(x,b),link(g.right[x][b],a));
        total+=dot(forward,other);
    }
    return total/area;
}

// Read all rotations and old layers together. The two long directions of each
// rectangle are indexed by their actual axes, including when the plane is reversed.
Slice read_slice(const Geometry& geo,const Lattice& box,const Field& field,int t) {
    Slice result;
    std::vector<std::array<Q,3>> staples(vol);
    auto edge=[t](int site,int axis){return 4*(t*vol+site)+axis+1;};
    for(int x=0;x<vol;++x)for(int a=0;a<3;++a)
        staples[x][a]=box.edge_staple(field,edge(x,a));
    constexpr std::array<int,3> strides={1,l,area};
    for(int a=0;a<3;++a)for(int b=a+1;b<3;++b) {
        const int normal=3-a-b;
        std::vector<rect::Tile> faces(vol);
        for(int x=0;x<vol;++x) {
            const int xa=geo.right[x][a], xb=geo.right[x][b];
            faces[x]=rect::tile({field[edge(x,a)],field[edge(xa,b)],
                                 field[edge(xb,a)],field[edge(x,b)]},
                                {staples[x][a],staples[xa][b],staples[xb][a],staples[x][b]});
        }
        for(int x=0;x<vol;++x) {
            const auto& tile=faces[x];
            const auto& along_a=faces[geo.right[x][a]];
            const auto& along_b=faces[geo.right[x][b]];
            auto& flat=result.plane[normal][(x/strides[normal])%l];
            flat.tangential_trace+=tile.face/area;
            const double pol=(normal+1)%3==a?1.:-1.;
            for(int h=0;h<2;++h) {
                const auto& lo=h?tile.integrated:tile.detour;
                const auto& hi_a=h?along_a.integrated:along_a.detour;
                const auto& hi_b=h?along_b.integrated:along_b.detour;
                const double long_a=dot(lo[1],hi_a[3]),long_b=dot(lo[2],hi_b[0]);
                const double face=h?tile.face4:tile.face;
                flat.tangent[h]+=pol*(long_a-long_b)/l;
                for(int n:{a,b}) {
                    const int transverse=(n==a)?b:a;
                    const double sign=((n+1)%3==transverse)?1.:-1.;
                    auto& vertical=result.plane[n][(x/strides[n])%l];
                    vertical.short_normal[h]+=sign*(transverse==a?long_a:long_b)/l;
                    vertical.magnetic[h]+=sign*face/l;
                }
            }
        }
    }
    for(int n=0;n<3;++n)for(const auto& plane:result.plane[n])for(int h=0;h<2;++h)
        result.volume_magnetic[n][h]+=plane.magnetic[h]/std::sqrt(l);
    return result;
}

ReadPair wall(const Slice& slice,int n,int z) {
    const auto& near=slice.plane[n][(z+1)%l];
    const auto& far=slice.plane[n][(z+2)%l];
    ReadPair result{};
    for(int h=0;h<2;++h) {
        result[0][h]=near.short_normal[h]-(near.tangent[h]+far.tangent[h])/2
                     -(17./16)*near.magnetic[h];
        result[1][h]=near.magnetic[h];
    }
    return result;
}

void all_cuts(const Circle& circle,Frame& out) {
    constexpr double weight=1./(nt*3*l);
    for(int t=0;t<nt;++t)for(int n=0;n<3;++n)for(int z=0;z<l;++z) {
        const auto& here=circle[t];
        const double s=(here.plane[n][z].tangential_trace+
                        circle[(t+nt/2)%nt].plane[n][z].tangential_trace)/2;
        const auto g=wall(here,n,z);
        const double low=s<midpoint, centered=s-midpoint;
        for(int j=0;j<=3;++j) {
            Levels source{};
            for(int sign:{-1,1}) {
                const auto& m=circle[mod(t+sign*j,nt)].volume_magnetic[n];
                for(int h=0;h<2;++h)source[h]+=m[h]/2;
            }
            if(j<=2)for(int w=0;w<2;++w)
                out[34+2*j+w]+=weight*g[w][0]*source[0];
            if(j==0)continue;
            std::array<double,2> response{};
            for(int w=0;w<2;++w)
                response[w]=j==1?(g[w][0]*source[1]+g[w][1]*source[0])/2:
                                 g[w][1]*source[1];
            const auto b=response[0],m=response[1];
            const std::array<double,6> row={b,m,centered*m,s*m,low*b,low*m};
            for(int w=0;w<6;++w)out[3*w+j-1]+=weight*row[w];
        }
        const std::array<double,3> words={g[0][0],g[1][0],centered*g[1][0]};
        int column=18;
        for(int a=0;a<3;++a)for(int b=a;b<3;++b)
            out[column++]+=weight*words[a]*words[b];
        for(double indicator:{low,1-low})for(int a=0;a<2;++a)for(int b=a;b<2;++b)
            out[column++]+=weight*indicator*words[a]*words[b];
        out[30]+=weight*s*s*words[1]*words[1];
        out[31]+=weight*low;
        out[32]+=weight*s;
        out[33]+=weight*s*s;
    }
}

void cost_cut(const Geometry& geometry,const Lattice& slab,const Field& parent,
              const Circle& circle,int chain,int frame,int cut,double* out) {
    const int t=(chain+frame)%72+72*cut,old=(chain+frame+cut)%l;
    constexpr int n=2;
    const Plane p(old);
    const auto start=restrict_time(parent,t);
    const auto direct=three_words(geometry,slab,start,half,p);
    const auto raw=whole(direct.raw),integral=whole(direct.integral);
    const auto g=wall(circle[t],n,old);
    out[0]=t;out[1]=old;
    out[2]=circle[t].plane[n][old].tangential_trace;
    out[3]=circle[(t+nt/2)%nt].plane[n][old].tangential_trace;
    for(int w=0;w<2;++w) {
        out[4+w]=raw[1+w];out[6+w]=integral[1+w];
        if(std::abs(raw[1+w]-g[w][0])>2e-12 ||
           std::abs(integral[1+w]-g[w][1])>2e-12)
            throw std::logic_error("whole-plane wall mismatch");
    }
    const auto edges=active_edges(old);
    for(int arm=0;arm<arm_count;++arm) {
        const U64 index=((24ULL*chain+frame)*cut_count+cut)*arm_count+arm;
        Random rng(mix(870431566218049ULL+1000000007ULL*l+index));
        auto f=start;
        Local sites{};
        for(int step=1;step<=22;++step) {
            update(slab,f,edges,rng);
            if(step<8||step%2)continue;
            const auto v=three_words(geometry,slab,f,half,p).integral;
            for(int x=0;x<area;++x)for(int w=1;w<3;++w)sites[x][w]+=v[x][w]/8;
        }
        if(arm==0&&frame==0) {
            support_audit(start,f,edges);
            if(std::abs(old_trace_from_links(geometry,f,half,n,old)-out[2])>2e-13)
                throw std::logic_error("an old-wall trace changed inside the arm");
        }
        const auto mean=whole(sites);
        for(int w=0;w<2;++w)out[8+2*arm+w]=mean[1+w];
    }
    for(int j=1;j<=3;++j)for(int dir=0;dir<2;++dir) {
        const auto& m=circle[mod(t+(dir?j:-j),nt)].volume_magnetic[n];
        out[16+4*(j-1)+2*dir]=m[0];
        out[17+4*(j-1)+2*dir]=m[1];
    }
}

Frame measure(const Geometry& geometry,const Lattice& full,const Lattice& slab,
              const Field& parent,int chain,int frame) {
    Circle circle{};
    for(int t=0;t<nt;++t)circle[t]=read_slice(geometry,full,parent,t);
    if(chain==0&&frame==0)for(int t=0;t<nt;++t)for(int n=0;n<3;++n)for(int z=0;z<l;++z) {
        if(std::abs(old_trace_from_links(geometry,parent,t,n,z)-circle[t].plane[n][z].tangential_trace)>2e-13)
            throw std::logic_error("old field does not match the direct four-link trace");
    }
    Frame out{};
    all_cuts(circle,out);
    for(int k=0;k<cut_count;++k)
        cost_cut(geometry,slab,parent,circle,chain,frame,k,&out[global_size+k*cut_size]);
    const auto id=paired::field_id(parent);
    std::copy(id.begin(),id.end(),out.end()-2);
    return out;
}
}

int main(int argc,char** argv) {
    using namespace stratified;
    if(argc!=3)return 2;
    const int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]);
    if(chain<0||chain>=24||frames<1||frames>24)return 2;
    Geometry geometry(l);
    Lattice full(l,nt,true),slab(l,width,false);
    Random rng(681924130527841ULL+paired::stream_offset(l,chain));
    auto parent=full.initialize(rng,chain%2);
    for(int step=0;step<320;++step)full.sweep(parent,beta,rng);
    for(int frame=0;frame<frames;++frame) {
        for(int step=0;step<5;++step)full.sweep(parent,beta,rng);
        const auto row=measure(geometry,full,slab,parent,chain,frame);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
