// Reuse the original Wilson transfer, magnetic source, old-sheet kernel, and coordinates.
#include "old-plane-lib.hpp"

namespace bent {
using namespace magnetic37;
using Triple=std::array<double,3>;
using Reading=std::array<Triple,2>;
using Row=std::array<double,82>;
constexpr int cuts=12, frames=20;
constexpr U64 outer_seed=981364257190631ULL, source_seed=796328405712087ULL, cost_seed=685247136906211ULL;

int back(int u,int axis) {
    const int k=std::array<int,3>{1,l,l*l}[axis];
    return u+(u/k%l==0?l-1:-1)*k;
}
int edge(int t,int u,int d) {return 4*(t*vol+u)+d+1;}
struct Site {rect::Tile xy; std::array<rect::Tile,2> vertical; std::array<Q,3> staple{},mean{};};

std::array<Reading,l> read_layers(const Geometry& geo,const Lattice& box,const Field& f,int t,int old) {
    const int lo=mod(old+1,l),hi=mod(old+2,l);
    auto use=[&](int u){return old<0||u/area==lo||u/area==hi;};
    auto link=[&](int u,int d)->const Q&{return f[edge(t,u,d)];};
    std::vector<Site> table(vol);
    for(int u=0;u<vol;++u)if(use(u))for(int d=0;d<3;++d) {
        Q h=box.edge_staple(f,edge(t,u,d));
        table[u].staple[d]=h;
        if(d==2)continue;
        const double n=std::sqrt(dot(h,h)),m=n>0?rect::ratios(beta*n)[1]/n:0.;
        for(double& x:h)x*=m;
        table[u].mean[d]=h;
    }
    auto tile=[&](int u,int d,int k){
        const int ud=geo.right[u][d],uk=geo.right[u][k];
        return rect::tile({link(u,d),link(ud,k),link(uk,d),link(u,k)},
                          {table[u].staple[d],table[ud].staple[k],table[uk].staple[d],table[u].staple[k]});
    };
    for(int u=0;u<vol;++u)if(use(u)) {
        table[u].xy=tile(u,0,1);
        if(old<0||u/area==lo)for(int d=0;d<2;++d)table[u].vertical[d]=tile(u,d,2);
    }
    auto cap=[&](int u,int d,int k,bool positive){
        const int p=positive?u:back(u,k);
        const int top=positive?geo.right[u][k]:p;
        const Q& left=link(p,k);const Q& right=link(geo.right[p][d],k);
        return positive?mul(mul(left,table[top].mean[d]),inverse(right)):
                        mul(mul(inverse(left),table[top].mean[d]),right);
    };
    std::array<Reading,l> out{};
    for(int u=0;u<vol;++u)if(old<0||u/area==lo) {
        const int z=mod(u/area-1,l);
        for(int d=0;d<2;++d) {
            const int k=1-d, ud=geo.right[u][d];
            const double sign=d?-1.:1.;
            const auto& v=table[u].vertical[d];
            double chair=0,integral=0;
            for(int positive:{0,1}) {
                const int p=positive?u:back(u,k);
                const int slot=d==0?(positive?0:2):(positive?3:1);
                const auto& h=table[p].xy;
                chair+=dot(v.detour[0],h.detour[slot])/2;
                integral+=(dot(v.integrated[0],cap(u,d,k,positive))+
                           dot(cap(u,d,2,true),h.integrated[slot]))/4;
            }
            for(int rb=0;rb<2;++rb) {
                auto path=[rb](const rect::Tile& t,int s)->const Q&{return rb?t.integrated[s]:t.detour[s];};
                const double m=rb?v.face4:v.face;
                const double short_rect=dot(path(v,1),path(table[ud].vertical[d],3));
                double tangent=0;
                for(int at:{u,geo.right[u][2]}) {
                    tangent+=dot(path(table[at].xy,d==0?1:2),
                                 path(table[geo.right[at][d]].xy,d==0?3:0))/2;
                }
                auto& g=out[z][rb];
                g[0]+=sign*m/l;
                g[1]+=sign*(short_rect-tangent-17*m/16)/l;
                g[2]+=sign*((rb?integral:chair)-m)/l;
            }
        }
    }
    return out;
}

Field slab_part(const Field& f,int first,int n) {
    Field out(4*vol*n);
    for(int t=0;t<n;++t)std::copy_n(f.begin()+4*vol*mod(first+t,nt),4*vol,out.begin()+4*vol*t);
    return out;
}

std::vector<int> inner_edges(int segments) {
    std::vector<int> es;
    for(int t=0;t<segments;++t)for(int u=0;u<vol;++u) {
        const int e=4*(t*vol+u);es.push_back(e);
        if(t>0)for(int d=1;d<=3;++d)es.push_back(e+d);
    }
    return es;
}

Row observe_cut(const Geometry& geo,const Lattice& full,const Lattice& oldbox,
                const Lattice& center,const Lattice& side,const Field& f,
                const strata::Two& id,int i,int j,int k) {
    const int t=(i+j)%24+24*k,z=mod(i+2*j+k,l);
    const U64 seq=(static_cast<U64>(frames)*i+j)*cuts+k;
    Row r{};r[0]=t;r[1]=z;r[2]=id[0];r[3]=id[1];
    const auto original=read_layers(geo,full,f,t,z)[z];
    for(int b=0;b<2;++b)for(int g=0;g<3;++g)r[4+3*b+g]=original[b][g];
    for(int s=0;s<2;++s)for(int lag=1;lag<=3;++lag) {
        const auto v=strata::volume_magnet(geo,full,f,mod(t+(s?lag:-lag),nt));
        for(int b=0;b<2;++b)r[10+6*s+2*(lag-1)+b]=v[b];
    }
    Field left=slab_part(f,t-4,4),mid=slab_part(f,t-1,3),right=slab_part(f,t+1,4);
    const U64 base=source_seed+1000000007ULL*l+4*seq;
    Random rl(mix(base)),rm(mix(base+1)),rr(mix(base+2));
    static const auto mid_edges=inner_edges(2),side_edges=inner_edges(3);
    for(int sweep=1;sweep<=8;++sweep) {
        update(side,left,side_edges,rl);update(center,mid,mid_edges,rm);update(side,right,side_edges,rr);
        if(sweep%2)continue;
        int draw=sweep/2-1;
        const auto layers=read_layers(geo,center,mid,1,-1);
        for(int g=0;g<3;++g) {
            r[22+6*draw+g]=layers[z][1][g];
            for(auto& layer:layers)r[22+6*draw+3+g]+=layer[1][g]/l;
        }
        r[46+6*draw]=r[10];r[46+6*draw+3]=r[16];
        for(int lag:{2,3}) {
            r[46+6*draw+lag-1]=strata::volume_magnet(geo,side,left,4-lag)[1];
            r[46+6*draw+3+lag-1]=strata::volume_magnet(geo,side,right,lag-1)[1];
        }
    }
    const Field start=restrict_time(f,t);const auto old_edges=active_edges(z);
    for(int a=0;a<4;++a) {
        Random rng(mix(cost_seed+1000000007ULL*l+4*seq+a));Field field=start;
        for(int step=1;step<=22;++step) {
            update(oldbox,field,old_edges,rng);if(step<8||step%2)continue;
            const auto g=read_layers(geo,oldbox,field,half,z)[z][1];
            for(int h=0;h<3;++h)r[70+3*a+h]+=g[h]/8;
        }
        if(a==0&&j==0&&k==0)support_audit(start,field,old_edges);
    }
    return r;
}

void fixture_bent() {
    Geometry geo(l);Lattice full(l,nt,true);Random rng(paired::outer_seed+paired::stream_offset(l,0));
    auto f=full.initialize(rng,false);for(int j=0;j<325;++j)full.sweep(f,beta,rng);
    const auto id=paired::field_id(f);
    double err=0,chair_error=0;
    for(int t:{0,1,nt-1}) {
        const auto all=read_layers(geo,full,f,t,-1);
        for(int old=0;old<l;++old) {
            const auto data=three_words(geo,full,f,t,Plane(old));const auto loc=read_layers(geo,full,f,t,old)[old];
            for(int b=0;b<2;++b) {
                const auto g=whole(b?data.integral:data.raw);
                err=std::max({err,std::abs(g[2]-loc[b][0]),std::abs(g[1]-loc[b][1])});
                for(int j=0;j<3;++j)err=std::max(err,std::abs(loc[b][j]-all[old][b][j]));
            }
            double direct=0;
            for(int u=0;u<vol;++u)if(u/area==mod(old+1,l))for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                Q path=identity;int site=u;
                for(int a:{3,d+1,-3,sign*(2-d),-d-1,-sign*(2-d)}) {
                    const int h=std::abs(a)-1;
                    if(a<0)site=back(site,h);
                    const auto& q=f[edge(t,site,h)];path=mul(path,a>0?q:inverse(q));
                    if(a>0)site=geo.right[site][h];
                }
                if(site!=u)throw std::logic_error("open chair path");
                direct+=(d?-1.:1.)*path[0]/(2*l);
            }
            chair_error=std::max(chair_error,std::abs(direct-loc[0][2]-loc[0][0]));
        }
    }
    if(err>2e-13||chair_error>2e-13)throw std::logic_error("Wilson loop fixture mismatch");
    std::cout<<std::setprecision(17)<<id[0]<<' '<<id[1]<<' '<<err<<' '<<chair_error<<'\n';
}
}

int main(int argc,char** argv) {
    using namespace bent;
    if(argc==2&&std::string(argv[1])=="--fixture"){fixture_bent();return 0;}
    if(argc!=2)return 2;
    const int i=std::stoi(argv[1]);if(i<0||i>=32)return 2;
    Geometry geo(l);Lattice box(l,nt,true),oldbox(l,width,false),center(l,3,false),side(l,4,false);
    Random rng(bent::outer_seed+paired::stream_offset(l,i));auto f=box.initialize(rng,i%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j) {
        for(int b=0;b<5;++b)box.sweep(f,beta,rng);
        const auto id=paired::field_id(f);
        for(int k=0;k<bent::cuts;++k) {
            const auto row=observe_cut(geo,box,oldbox,center,side,f,id,i,j,k);
            std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
        }
    }
    return std::cout.good()?0:3;
}
