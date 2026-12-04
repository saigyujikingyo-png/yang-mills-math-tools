// A separate four-box price. Both sheets keep their original tangent links.
#define RECT_OBSERVER_LIBRARY
#include "../joint-rectangle/observer.cpp"
#include "../paired-prefix/field.hpp"

namespace price {
constexpr int sites=12, branches=8;
using Plane=std::array<double,2>;
using Row=std::array<double,40>;
using Records=std::array<Row,sites>;
struct Cut {int time,z;};
using Cuts=std::array<Cut,sites>;
int wrap(int x,int n){return (n+x%n)%n;}

Plane plane(const Geometry& geom,const Lattice& box,const Field& f,int t,int z){
    const int area=geom.l*geom.l, offset=area*z;
    std::vector<rect::Tile> tiles(area);
    std::vector<std::array<Q,2>> staples(area);
    const auto edge=[&](int xy,int axis){return 4*(t*geom.v+offset+xy)+1+axis;};
    for(int xy=0;xy<area;++xy)for(int a=0;a<2;++a)
        staples[xy][a]=box.edge_staple(f,edge(xy,a));
    for(int xy=0;xy<area;++xy){
        const int x=geom.right[offset+xy][0]-offset,y=geom.right[offset+xy][1]-offset;
        tiles[xy]=rect::tile({f[edge(xy,0)],f[edge(x,1)],f[edge(y,0)],f[edge(xy,1)]},
                             {staples[xy][0],staples[x][1],staples[y][0],staples[xy][1]});
    }
    Plane result{};
    for(int xy=0;xy<area;++xy){
        const auto &lo=tiles[xy], &x=tiles[geom.right[offset+xy][0]-offset],
                   &y=tiles[geom.right[offset+xy][1]-offset];
        result[0]+=(dot(lo.detour[1],x.detour[3])-dot(lo.detour[2],y.detour[0]))/geom.l;
        result[1]+=(dot(lo.integrated[1],x.integrated[3])-dot(lo.integrated[2],y.integrated[0]))/geom.l;
    }
    return result;
}

void update(const Geometry& g,const Lattice& box,Field& f,const Cuts& cuts,Random& rng){
    for(const auto& cut:cuts)for(int delta=-4;delta<=3;++delta){
        const int t=wrap(cut.time+delta,nt);
        for(int x=0;x<g.v;++x){
            const int e=4*(t*g.v+x);
            box.update_edge(f,e,beta,rng);
            if(delta==-4)continue;
            for(int mu=1;mu<=3;++mu)
                if(!(delta==0 && x/(g.l*g.l)==cut.z && mu<=2))
                    box.update_edge(f,e+mu,beta,rng);
        }
    }
}

Records measure(const Geometry& g,const Lattice& box,const Field& f,int id,int frame){
    Cuts cuts{};
    Records output{};
    auto tag=paired::field_id(f);
    for(int j=0;j<sites;++j){
        cuts[j]={(id+frame)%24+24*j,(id+frame+(j%6))%g.l};
        auto s=cuts[j];
        auto u=plane(g,box,f,s.time,s.z), target=plane(g,box,f,s.time,(s.z+2)%g.l);
        auto& row=output[j];
        row[0]=u[0];row[1]=u[1];row[2]=target[0];row[3]=target[1];
        row[4]=s.time;row[5]=s.z;row[6]=tag[0];row[7]=tag[1];
        if(j>=6 && (s.z!=cuts[j-6].z||s.time-cuts[j-6].time!=nt/2))
            throw std::logic_error("antipodal cut mismatch");
    }
    for(int branch=0;branch<branches;++branch){
        Field y=f;
        Random arm(mix(926381470159471ULL+paired::stream_offset(g.l,id)+256ULL*frame+branch));
        for(int pass=1;pass<=8;++pass){
            update(g,box,y,cuts,arm);
            if(pass%2!=0)continue;
            for(int j=0;j<sites;++j){
                const auto s=cuts[j];
                output[j][8+4*branch+pass/2-1]=plane(g,box,y,s.time,(s.z+2)%g.l)[1];
                if(frame==0&&branch==0&&pass==8)for(int x=0;x<g.v;++x){
                    int center=4*(s.time*g.v+x);
                    if(x/(g.l*g.l)==s.z && (f[center+1]!=y[center+1]||f[center+2]!=y[center+2]))
                        throw std::logic_error("old tangent sheet changed");
                    for(int dt:{-4,4})for(int mu=1;mu<=3;++mu){
                        const int e=4*(wrap(s.time+dt,nt)*g.v+x)+mu;
                        if(y[e]!=f[e])throw std::logic_error("buffer endpoint changed");
                    }
                }
            }
        }
    }
    return output;
}
}

int main(int argc,char** argv){
    if(argc!=5)return 2;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    if(l!=4||id<0||id>=32||frames<1||frames>16)return 2;
    Geometry g(l);Lattice box(l,nt,true);
    Random rng(std::stoull(argv[4])+paired::stream_offset(l,id));
    Field f=box.initialize(rng,id%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i){
        for(int j=0;j<5;++j)box.sweep(f,beta,rng);
        const auto rec=price::measure(g,box,f,id,i);
        for(const auto& row:rec)std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
