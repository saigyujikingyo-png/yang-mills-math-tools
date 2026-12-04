// Measure the two sheet predictors and the four conditional branches on the same field.
#define PAIRED_PREFIX_LIBRARY
#include "../paired-prefix/cost.cpp"
#include <algorithm>

namespace translated {
using namespace assay;
constexpr int cuts_per_frame=12, copies=4, width=98;
constexpr U64 outer_base=738194620517381ULL, inner_base=859273610428713ULL;
using Row=std::array<double,width>;
using Table=std::array<Row,cuts_per_frame>;

std::array<Cut,cuts_per_frame> layout(int l,int id,int frame){
    std::array<Cut,cuts_per_frame> cuts;
    for(int j=0;j<cuts_per_frame;++j)
        cuts[j]={(id+frame)%24+24*j,(id+frame+j%6)%l};
    return cuts;
}
Word terms(const Geometry& g,const Field& f,int t,int z){
    const int l=g.l,area=l*l,origin=z*area;
    std::vector<double> p(area);
    Word out{};
    for(int i=0;i<area;++i){
        int x=origin+i;
        p[i]=trace(g,f,t,x,0,1,1);
        out[0]+=trace(g,f,t,x,1,0,2)-trace(g,f,t,x,0,1,2);
    }
    for(int i=0;i<area;++i){
        const int x=origin+i;
        const int xx=g.right[g.right[x][0]][0]-origin,yy=g.right[g.right[x][1]][1]-origin;
        out[1]+=p[i]*(p[xx]-p[yy]);
    }
    for(double& a:out)a/=l;
    return out;
}
Word color_terms(const Geometry& g,const Lattice& box,Field& f,int t,int z){
    Word out{};
    for(int axis=0;axis<2;++axis)for(int parity=0;parity<2;++parity){
        std::vector<std::pair<int,Q>> initial,means;
        for(int xy=0;xy<g.l*g.l;++xy){
            const int transverse=axis==0?xy/g.l:xy%g.l;
            if(transverse%2!=parity)continue;
            const int e=spatial_edge(g,t,g.l*g.l*z+xy,axis);
            auto h=staple(box,f,e);Q q=h.h;
            for(double& a:q)a*=h.scale;
            initial.emplace_back(e,f[e]);means.emplace_back(e,q);
        }
        for(const auto& [e,q]:means)f[e]=q;
        const Word value=terms(g,f,t,z);
        for(int k=0;k<2;++k)out[k]+=value[k]/4;
        for(const auto& [e,q]:initial)f[e]=q;
    }
    return out;
}
double magnetic(const Geometry& g,const Lattice& box,const Field& f,int t,bool rb){
    double val=0;
    for(int x=0;x<g.v;++x)
        val+=rb?color_read(g,box,f,t,x):
             trace(g,f,t,x,0,2,1)-trace(g,f,t,x,1,2,1);
    return val/g.root;
}
bool pinned(int mode,int shift,int dt,int axis){
    if(dt!=0||axis==0)return false;
    if(mode==3)return true;
    if(mode==2)return shift==-1||shift==0||shift==1;
    return axis<=2 && shift==(mode==0?-1:0);
}
void walks(const Geometry& g,const Lattice& box,Field& f,
           const std::array<Cut,cuts_per_frame>& cuts,int mode,U64 seed){
    Random left(mix(seed)),middle(mix(seed+1)),right(mix(seed+2));
    for(int pass=0;pass<3;++pass)for(auto cut:cuts)for(int dt=-3;dt<=2;++dt){
        const int t=wrap(cut.time+dt,nt);
        for(int x=0;x<g.v;++x){
            int dz=wrap(x/(g.l*g.l)-cut.z,g.l);
            if(dz==g.l-1)dz=-1;
            int base=4*(t*g.v+x);
            box.update_edge(f,base,beta,dt<0?left:right);
            if(dt==-3)continue;
            auto& stream=dt<0?left:(dt>0?right:middle);
            for(int axis=1;axis<=3;++axis)
                if(!pinned(mode,dz,dt,axis))box.update_edge(f,base+axis,beta,stream);
        }
    }
}
void verify_pins(const Geometry& g,const Field& f,const Field& y,
                 const std::array<Cut,cuts_per_frame>& cuts,int mode){
    std::vector<bool> active(f.size(),false);
    for(auto cut:cuts)for(int dt=-3;dt<=2;++dt)for(int x=0;x<g.v;++x){
        const int base=4*(wrap(cut.time+dt,nt)*g.v+x);
        int dz=wrap(x/(g.l*g.l)-cut.z,g.l);
        if(dz==g.l-1)dz=-1;
        active[base]=true;
        for(int axis=1;axis<=3;++axis)
            if(dt!=-3&&!pinned(mode,dz,dt,axis))active[base+axis]=true;
    }
    for(size_t i=0;i<f.size();++i)if(!active[i] && y[i]!=f[i])
        throw std::logic_error("frozen buffer or translated sheet changed");
    for(int k=0;k<cuts_per_frame/2;++k)
        if(cuts[k].z!=cuts[k+6].z||cuts[k+6].time-cuts[k].time!=nt/2)
            throw std::logic_error("antipodal geometry");
}
Table measure(const Geometry& g,const Lattice& box,const Field& f,int id,int frame){
    Table table{};const auto cuts=layout(g.l,id,frame);
    auto key=paired::field_id(f);
    const std::array<int,4> lag{1,2,-1,-2};
    const U64 shift=paired::stream_offset(g.l,id);
    for(int j=0;j<cuts_per_frame;++j){
        const auto cut=cuts[j];const int t=cut.time,z=cut.z;auto& row=table[j];
        const auto u=terms(g,f,t,wrap(z-1,g.l)),v=terms(g,f,t,z);
        Word w{};for(int i=0;i<g.l*g.l;++i){
            auto x=site(g,f,cut,i);
            for(int k=0;k<2;++k)w[k]+=x[k]/g.l;
        }
        row[0]=u[0];row[1]=u[1];row[2]=v[0];row[3]=v[1];
        row[4]=w[0];row[5]=w[1]-17*w[0]/16;
        for(int k=0;k<4;++k){
            row[6+k]=magnetic(g,box,f,wrap(t+lag[k],nt),false);
            row[10+k]=magnetic(g,box,f,wrap(t+lag[k],nt),true);
        }
        row[14]=t;row[15]=z;row[16]=key[0];row[17]=key[1];
    }
    for(int b=0;b<copies;++b)for(int mode=0;mode<4;++mode){
        Field y=f;
        const U64 seed=inner_base+shift+10000ULL*frame+64ULL*b+4ULL*mode;
        walks(g,box,y,cuts,mode,seed);
        if(frame==0&&b==0)verify_pins(g,f,y,cuts,mode);
        for(int j=0;j<cuts_per_frame;++j){
            const auto cut=cuts[j];auto& row=table[j];int n=18+20*b;
            for(int k=0;k<4;++k)
                row[n+4*mode+k]=magnetic(g,box,y,wrap(cut.time+lag[k],nt),true);
            if(mode<2){
                const int z=mode==0?cut.z:wrap(cut.z-1,g.l);
                const auto value=color_terms(g,box,y,cut.time,z);
                row[n+16+2*mode]=value[0];row[n+17+2*mode]=value[1];
            }
        }
    }
    return table;
}
}
#ifndef TRANSLATED_LIBRARY
int main(int argc,char** argv){
    if(argc!=4)return 2;
    using namespace translated;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    if((l!=4&&l!=6)||id<0||id>=24||frames<1||frames>16)return 3;
    Geometry g(l);Lattice box(l,nt,true);
    Random outer(outer_base+paired::stream_offset(l,id));
    Field f=box.initialize(outer,id%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,outer);
    for(int k=0;k<frames;++k){
        for(int i=0;i<5;++i)box.sweep(f,beta,outer);
        auto obs=translated::measure(g,box,f,id,k);
        for(const auto& r:obs)std::cout.write(reinterpret_cast<const char*>(r.data()),sizeof(r));
    }
    return std::cout.good()?0:4;
}
#endif
