#include "z2-frozen-engine.hpp"
#define main first_branch_program
#include "branch.cpp"
#undef main

namespace magnetic37 {
using namespace branch37;
using Word=std::array<double,3>;
using Local=std::array<Word,area>;
using Gram=std::array<double,6>;
using Output=std::array<double,27>;
constexpr U64 parent_stream=652904731087361ULL,inner_stream=831675042918317ULL;

struct Values {Local raw{},integral{};};
Values three_words(const Geometry& g,const Lattice& box,const Field& f,int t,const Plane& p) {
    auto base=read(g,box,f,t,p);
    Values out;
    auto e=[t](int site,int d){return 4*(t*vol+site)+d+1;};
    for(int i=0;i<area;++i) {
        out.raw[i]={base.raw[i][0],base.raw[i][1],0.};
        out.integral[i]={base.integral[i][0],base.integral[i][1],0.};
        const int x=p.site[0][i];
        for(int d:{p.a,p.b}) {
            int a=e(x,d),b=e(g.right[x][d],p.z),c=e(g.right[x][p.z],d),h=e(x,p.z);
            const auto sq=rect::tile({f[a],f[b],f[c],f[h]},
                                     {box.edge_staple(f,a),box.edge_staple(f,b),
                                      box.edge_staple(f,c),box.edge_staple(f,h)});
            const double sign=d==p.a?1.:-1.;
            out.raw[i][2]+=sign*sq.face;out.integral[i][2]+=sign*sq.face4;
        }
    }
    return out;
}
Word whole(const Local& x) {
    Word result{};
    for(const auto& row:x)for(int i=0;i<3;++i)result[i]+=row[i]/l;
    return result;
}
void add(Output& o,int pos,const Word& a,const Word& b,double w) {
    for(int i=0;i<3;++i)for(int j=i;j<3;++j)o[pos++]+=w*(a[i]*b[j]+a[j]*b[i])/2;
}
Output measure(const Geometry& g,const Lattice& slab,const Field& f,int id,int frame) {
    Output out{};
    for(int cut=0;cut<cuts;++cut) {
        const int center=(id+frame)%18+18*cut,old=(id+frame+cut)%l;
        const Plane p(old);const auto edges=active_edges(old);
        const Field start=restrict_time(f,center);
        const auto bare=whole(three_words(g,slab,start,half,p).raw);
        add(out,18,bare,bare,1./cuts);
        std::array<Local,arms> sites{};std::array<Word,arms> planes{};
        for(int b=0;b<arms;++b) {
            const U64 index=((static_cast<U64>(id)*32+frame)*cuts+cut)*arms+b;
            Random rng(mix(inner_stream+index));Field y=start;
            for(int step=1;step<=22;++step) {
                update(slab,y,edges,rng);
                if(step>=8 && step%2==0) {
                    const auto q=three_words(g,slab,y,half,p).integral;
                    for(int i=0;i<area;++i)for(int k=0;k<3;++k)sites[b][i][k]+=q[i][k]/draws;
                }
            }
            if(b==0 && frame==0)support_audit(start,y,edges);
            planes[b]=whole(sites[b]);add(out,6,planes[b],planes[b],1./(arms*cuts));
        }
        const double w=1./(arms*(arms-1)*cuts);
        for(int a=0;a<arms;++a)for(int b=0;b<arms;++b)if(a!=b) {
            add(out,0,planes[a],planes[b],w);
            for(int x=0;x<area;++x)add(out,12,sites[a][x],sites[b][x],w/area);
        }
    }
    out[24]=static_cast<double>(cuts*arms*draws);
    const auto digest=paired::field_id(f);out[25]=digest[0];out[26]=digest[1];return out;
}
void magnetic_fixture() {
    Geometry g(l);Lattice full(l,nt,true);Random rng(paired::outer_seed+paired::stream_offset(l,0));
    auto f=full.initialize(rng,false);for(int i=0;i<325;++i)full.sweep(f,beta,rng);
    Output check{};
    for(int t=0;t<nt;++t)for(int z=0;z<l;++z)for(int a=0;a<3;++a) {
        const auto e=three_words(g,full,f,t,Plane(z,a));const auto v=whole(e.raw);
        add(check,0,v,v,1./(nt*l*3));
    }
    const auto digest=paired::field_id(f);
    std::cout<<std::setprecision(17)<<digest[0]<<' '<<digest[1]<<' '<<check[0]<<' '<<check[3]<<' '<<check[5]<<'\n';
}
}
int main(int argc,char** argv) {
    using namespace magnetic37;
    if(argc==2 && std::string(argv[1])=="--fixture"){magnetic_fixture();return 0;}
    if(argc!=3)return 2;
    const int id=std::stoi(argv[1]),n=std::stoi(argv[2]);if(!paired::admit(l,id,n))return 2;
    Geometry g(l);Lattice full(l,nt,true),slab(l,width,false);
    Random rng(parent_stream+paired::stream_offset(l,id));auto f=full.initialize(rng,id%2);
    for(int b=0;b<320;++b)full.sweep(f,beta,rng);
    for(int b=0;b<n;++b) {
        for(int j=0;j<5;++j)full.sweep(f,beta,rng);
        const auto r=measure(g,slab,f,id,b);
        std::cout.write(reinterpret_cast<const char*>(r.data()),sizeof(r));
    }
    return std::cout.good()?0:3;
}
