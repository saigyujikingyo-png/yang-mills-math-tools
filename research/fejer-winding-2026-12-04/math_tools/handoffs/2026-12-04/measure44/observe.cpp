// Direct signed loss rows for two fully buffered Wilson shear sources.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"
#include <deque>

namespace {
using boundary::Field;
using boundary::Lattice;
using U64=std::uint64_t;
constexpr double beta=2.299188;
constexpr int L=4, V=L*L*L, N=288, width=4, blocks=N/width, columns=100;
constexpr int magnetic=0, winding=1, cube=2, qword=3, hword=4, pword=5, mplane=6;
using Words=std::array<double,7>;
using Slice=std::array<Words,3>;
using Series=std::array<Slice,N>;
using Row=std::array<double,columns>;
constexpr std::array<double,3> wave={1./256,-11./64,1.};
constexpr std::array<std::array<int,2>,8> place={{{0,1},{1,1},{1,2},{2,2},{2,3},{3,3},{2,5},{3,5}}};
int wrap(int t) { return (t+N)%N; }
U64 mix(U64 x){
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
}
#include "local_tile.hpp"

namespace {
struct Geometry {
    std::array<std::array<int,3>,V> next{},coord{};
    Geometry(){
        for(int x=0;x<V;++x){
            int stride=1;
            for(int d=0;d<3;++d){
                coord[x][d]=x/stride%L;
                next[x][d]=x+stride*(coord[x][d]==L-1?1-L:1);
                stride*=L;
            }
        }
    }
};
const Geometry geometry;
using Links=std::array<Q,3>;
using Scalars=std::array<double,3>;
using FaceSet=std::array<local_tile::Tile,V>;
struct Read {Slice raw{},smooth{}; double plaquette=0;};

Q one_mean(Q staple) {
    const double norm=std::sqrt(dot(staple,staple));
    if(norm==0) return Q{};
    const double r=beta*norm;
    double ratio=0;
    for(int k=36;k>=1;--k)ratio=r/(2*(k+1)+r*ratio);
    for(auto& x:staple)x*=ratio/norm;
    return staple;
}

Read slice(const Lattice& box,const Field& field,int t,bool integrate) {
    auto edge=[&](int x,int d){return 4*(t*V+x)+1+d;};
    auto link=[&](int x,int d)->const Q&{return field[edge(x,d)];};
    std::array<Links,V> staples{};
    std::array<Scalars,V> loop{},iloop{};
    if(integrate)for(int x=0;x<V;++x)for(int d=0;d<3;++d)
        staples[x][d]=box.edge_staple(field,edge(x,d));
    for(int d=0;d<3;++d)for(int base=0;base<V;++base)if(geometry.coord[base][d]==0){
        Q u=identity,conditional=identity;
        int x=base;
        for(int i=0;i<L;++i,x=geometry.next[x][d]){
            u=mul(u,link(x,d));
            if(integrate)conditional=mul(conditional,one_mean(staples[x][d]));
        }
        for(int i=0;i<L;++i,x=geometry.next[x][d]){
            loop[x][d]=u[0];
            iloop[x][d]=integrate?conditional[0]:u[0];
        }
    }
    Read read;
    for(int x=0;x<V;++x)for(int n=0;n<3;++n){
        const int a=(n+1)%3,b=(n+2)%3;
        for(int d:{a,b})for(int target:{qword,hword}){
            const int direction=target==qword?n:(d==a?b:a);
            const int y=geometry.next[x][direction];
            const double sign=(d==a?1.:-1.)/(L*L);
            read.raw[n][target]+=sign*loop[x][d]*loop[y][d];
            read.smooth[n][target]+=sign*(iloop[x][d]*loop[y][d]+loop[x][d]*iloop[y][d])/2;
        }
    }
    FaceSet tiles;
    for(int a=0;a<3;++a)for(int b=a+1;b<3;++b){
        const int out=3-a-b;
        for(int x=0;x<V;++x){
            const int xa=geometry.next[x][a],xb=geometry.next[x][b];
            tiles[x]=local_tile::tile({link(x,a),link(xa,b),link(xb,a),link(x,b)},
                            {staples[x][a],staples[xa][b],staples[xb][a],staples[x][b]},integrate);
            read.plaquette+=tiles[x].face/(3*V);
        }
        for(int x=0;x<V;++x){
            const auto& here=tiles[x]; const auto& other=tiles[geometry.next[x][out]];
            for(int n:{a,b}){
                const int tan=n==a?b:a;
                const double sign=(n+1)%3==tan?1.:-1.;
                read.raw[n][pword]+=sign*here.face*other.face/(L*L);
                read.smooth[n][pword]+=sign*(here.axis[0]*other.axis[1]+here.axis[1]*other.axis[0])/(2*L*L);
                read.raw[n][mplane]+=sign*here.face/(L*L);
                read.smooth[n][mplane]+=sign*here.face4/(L*L);
            }
        }
    }
    for(auto* values:{&read.raw,&read.smooth})for(auto& each:*values){
        each[magnetic]=std::sqrt(L)*each[mplane];
        each[winding]=each[qword]-each[hword]/2;
        each[cube]=each[pword]-2*each[mplane];
    }
    return read;
}

void step_block(const Lattice& box,Field& f,int wall,Random& rng){
    for(int k=0;k<width;++k){
        const int t=wrap(wall+k);
        for(int x=0;x<V;++x){
            const int e=4*(t*V+x);
            box.update_edge(f,e,beta,rng);
            if(k)for(int d=1;d<4;++d)box.update_edge(f,e+d,beta,rng);
        }
    }
}

double pair(const Series& series,int wall,int axis,int j,int a,int b){
    constexpr double quarter=.25;
    const int u=place[j-1][0],v=place[j-1][1];
    const auto& left=series[wrap(wall-u)][axis]; const auto& right=series[wrap(wall+v)][axis];
    const auto& revleft=series[wrap(wall-v)][axis]; const auto& revright=series[wrap(wall+u)][axis];
    return quarter*(left[a]*right[b]+left[b]*right[a]+revleft[a]*revright[b]+revleft[b]*revright[a]);
}

Row frame(const Lattice& box,const Field& parent,int offset,int draws,U64 seed){
    Field field=parent;
    Series bare{},first{},avg{};
    Row row{};
    for(int b=0;b<blocks;++b){
        const int wall=offset+width*b;
        Random rng(mix(seed+b));
        for(int draw=0;draw<draws;++draw){
            if(draw)step_block(box,field,wall,rng);
            // The fixed wall contributes its unmodified spatial links for every inner reading.
            for(int k=(draw?1:0);k<width;++k){
                const int t=wrap(wall+k);
                const auto s=slice(box,field,t,k!=0);
                if(!draw){
                    bare[t]=s.raw; first[t]=s.smooth; row[61]+=s.plaquette/N;
                }
                for(int n=0;n<3;++n)for(int w=0;w<7;++w)
                    avg[t][n][w]+=s.smooth[n][w]/(k?draws:1);
            }
        }
    }
    const double norm=1./(blocks*3);
    const std::array<const Series*,3> methods={&avg,&first,&bare};
    for(int b=0;b<blocks;++b)for(int n=0;n<3;++n){
        const int t=offset+width*b;
        for(int group=0;group<3;++group)for(int w:{winding,cube})for(int j=1;j<=8;++j){
            const auto& arm=*methods[group];
            row[16*group+8*(w-1)+j-1]+=norm*pair(arm,t,n,j,w,magnetic);
        }
        for(int w:{winding,cube}){
            double loss=0.;
            for(int j=1;j<=3;++j)
                loss+=wave[j-1]*(pair(avg,t,n,j,w,magnetic)-pair(avg,t,n,j+2,w,magnetic));
            row[48+w-1]+=norm*loss;
            row[59+w-1]+=norm*pair(avg,t,n,2,w,w);
        }
        double l=0,r=0; int ix=50;
        for(int i=1;i<=3;++i){
            const double li=avg[wrap(t-i)][n][magnetic], ri=avg[wrap(t+i)][n][magnetic];
            l+=wave[i-1]*li; r+=wave[i-1]*ri;
            for(int j=i;j<=3;++j)row[ix++]+=norm*(li*avg[wrap(t+j)][n][magnetic]+ri*avg[wrap(t-j)][n][magnetic])/2;
        }
        row[56]+=norm*l*r;
        for(int w=qword;w<=mplane;++w)for(int j=1;j<=8;++j)
            row[64+8*(w-qword)+j-1]+=norm*pair(avg,t,n,j,w,magnetic);
    }
    for(int t=0;t<N;++t)for(int n=0;n<3;++n){
        for(int w:{winding,cube})row[57+w-1]+=bare[t][n][w]*bare[t][n][w]/(3*N);
        for(int j=0;j<=2;++j)row[96+j]+=bare[t][n][mplane]*bare[wrap(t+j)][n][magnetic]/(3*N);
    }
    const auto id=paired::field_id(parent); row[62]=id[0];row[63]=id[1];
    row[99]=draws;
    return row;
}

void geometry_check(){
    Lattice box(L,N,true);
    Random rng(38170139);
    auto field=box.initialize(rng,true);
    const int t=5;
    auto raw=slice(box,field,t,true);
    auto link=[&](int x,int d){return field[4*(t*V+x)+1+d];};
    auto face=[&](int x,int a,int b){
        return mul(mul(mul(link(x,a),link(geometry.next[x][a],b)),
                       inverse(link(geometry.next[x][b],a))),inverse(link(x,b)))[0];
    };
    auto winding_loop=[&](int x,int a){
        Q loop=identity;
        for(int i=0;i<L;++i,x=geometry.next[x][a])loop=mul(loop,link(x,a));
        return loop[0];
    };
    for(int n=0;n<3;++n){
        const int a=(n+1)%3,b=(n+2)%3;
        double want_cube=0,want_wind=0,want_m=0;
        for(int x=0;x<V;++x){
            const double u=face(x,a,n),v=face(x,b,n);
            want_cube+=((1-u)*(1-face(geometry.next[x][b],a,n))-(1-v)*(1-face(geometry.next[x][a],b,n)))/(L*L);
            want_m+=(u-v)/std::sqrt(V);
            const double wa=winding_loop(x,a),wb=winding_loop(x,b);
            want_wind+=(wa*(winding_loop(geometry.next[x][n],a)-.5*winding_loop(geometry.next[x][b],a))
                       -wb*(winding_loop(geometry.next[x][n],b)-.5*winding_loop(geometry.next[x][a],b)))/(L*L);
        }
        if(std::abs(want_cube-raw.raw[n][cube])>1.e-12 ||std::abs(want_m-raw.raw[n][magnetic])>1.e-12 ||
           std::abs(want_wind-raw.raw[n][winding])>1.e-12)throw std::logic_error("bare geometry/normalization");
    }
    auto gauged=field;
    std::vector<Q> gauge(N*V);
    for(auto& x:gauge)x=rng.haar();
    for(int ti=0;ti<N;++ti)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
        int s=ti*V+x,next=d?ti*V+geometry.next[x][d-1]:wrap(ti+1)*V+x;
        gauged[4*s+d]=mul(mul(gauge[s],field[4*s+d]),inverse(gauge[next]));
    }
    auto transformed=slice(box,gauged,t,true);
    for(int n=0;n<3;++n)for(int w=0;w<7;++w)
        if(std::abs(transformed.smooth[n][w]-raw.smooth[n][w])>2.e-12)throw std::logic_error("integrated gauge");
    auto left=field,both=field;
    Random a(397),b(397),c(735);
    step_block(box,left,0,a);step_block(box,both,4,c);step_block(box,both,0,b);
    for(int ti=0;ti<width;++ti)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
        int e=4*(ti*V+x)+d;
        if(left[e]!=both[e]||(!ti&&d&&left[e]!=field[e]))throw std::logic_error("fixed-wall factorization");
    }
}
}

int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--geometry"){geometry_check();return 0;}
    if(argc!=8)return 2;
    int ch=std::stoi(argv[1]),frames=std::stoi(argv[2]),warmup=std::stoi(argv[3]),
        stride=std::stoi(argv[4]),draws=std::stoi(argv[5]);
    if(ch<0||ch>=32||frames<=0||warmup<0||stride<0||draws<1)return 2;
    const auto offset=paired::stream_offset(L,ch);
    Random rng(std::stoull(argv[6])+offset);
    const auto inner=std::stoull(argv[7])+offset;
    Lattice box(L,N,true);
    auto field=box.initialize(rng,ch%2);
    for(int s=0;s<warmup;++s)box.sweep(field,beta,rng);
    for(int f=0;f<frames;++f){
        for(int s=0;s<stride;++s)box.sweep(field,beta,rng);
        const auto row=frame(box,field,(ch+f)%width,draws,inner+1000ULL*f);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
