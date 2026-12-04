#define LOCAL42_READER_LIBRARY
#include "observe.cpp"

namespace {
constexpr int side = 6, normal = 2;
void close(double a, double b) {
    if (std::abs(a-b)>3.e-12) throw std::runtime_error("production field geometry mismatch");
}
Four at(const Geometry& g, const Lattice& box, const Field& f, int sign=1) {
    Planes p{}, smooth{};
    planes(g, box, f, 0, false, p, smooth);
    return words(p, side, normal, 0, sign);
}
Four direct(const Geometry& g, const Field& f, int sign) {
    Four row{};
    const int z=sign==1?1:side-2;
    auto loop=[&](int x,int d,int e,bool elongated) {
        Q u=identity;
        const std::vector<int> steps=elongated?std::vector<int>{d+1,d+1,e+1,-d-1,-d-1,-e-1}:
                                                 std::vector<int>{d+1,e+1,-d-1,-e-1};
        for(int step:steps) {
            const int a=std::abs(step)-1;
            if(step<0) x+=g.stride[a]*(g.coord(x,a)==0?side-1:-1);
            const auto& link=f[4*x+a+1];
            u=mul(u,step>0?link:inverse(link));
            if(step>0) x=g.next[x][a];
        }
        return u[0];
    };
    for(int x=0;x<g.volume;++x) {
        const int layer=g.coord(x,normal);
        const double flat=(loop(x,0,1,true)-loop(x,1,0,true))/side;
        if(layer==0) row[3]+=flat;
        if(layer==z || layer==(z+1)%side) row[1]-=flat/2;
        if(layer!=z) continue;
        for(int a=0;a<2;++a) {
            const double s=(a==0?1.:-1.)/side;
            const double p=loop(x,a,2,false);
            const double q=loop(g.next[x][1-a],a,2,false);
            row[0]+=s*p;
            row[1]+=s*loop(x,a,2,true);
            row[2]+=s*p*q;
        }
    }
    row[1]-=17*row[0]/16;
    return row;
}
void geometry() {
    Geometry g(side); Lattice box(side,nt,true);
    Field f(nt*4*g.volume,identity);
    const int e=4*(side*side)+1;
    const int v=4*(side*side+side)+3;
    Four diff{};
    for(int ie:{0,1})for(int iv:{0,1}) {
        f[e][0]=ie?-1.:1.;f[v][0]=iv?-1.:1.;
        const auto row=at(g,box,f);
        for(int k=0;k<4;++k)diff[k]+=(ie==iv?1.:-1.)*row[k];
    }
    for(int i=0;i<4;++i)close(diff[i],i==2?4./side:0.);
    Random rng(2419826037ULL);
    for(int i=0;i<4*g.volume;++i) f[i]=rng.haar();
    const auto pos=at(g,box,f),neg=at(g,box,f,-1);
    for(int sign:{-1,1}) {
        const auto oracle=direct(g,f,sign), prod=at(g,box,f,sign);
        for(int i=0;i<4;++i) close(oracle[i],prod[i]);
    }
    Field reflected=f, swapped=f;
    for(int x=0;x<g.volume;++x)for(int a=0;a<3;++a) {
        int layer=g.coord(x,2);
        const int xy=x-layer*side*side;
        int other=xy+wrap(-layer,side)*side*side;
        if(a==2)other=xy+wrap(-layer-1,side)*side*side;
        reflected[4*x+1+a]=a==2?inverse(f[4*other+1+a]):f[4*other+1+a];
        const int trans=g.coord(x,1)+side*g.coord(x,0)+side*side*layer;
        swapped[4*x+1+a]=f[4*trans+1+(a==2?2:1-a)];
    }
    const auto theta=at(g,box,reflected), exch=at(g,box,swapped);
    for(int i=0;i<4;++i){close(theta[i],neg[i]);close(exch[i],-pos[i]);}
    std::vector<Q> gauge(g.volume);
    for(auto& x:gauge)x=rng.haar();
    for(int x=0;x<g.volume;++x)for(int a=0;a<3;++a) {
        auto& u=f[4*x+1+a];
        u=mul(mul(gauge[x],u),inverse(gauge[g.next[x][a]]));
    }
    for(int x=0;x<g.volume;++x)for(int a=0;a<4;++a)
        if(a==0||g.coord(x,2)>2) f[4*x+a]=rng.haar();
    const auto changed=at(g,box,f);
    for(int i=0;i<4;++i) close(changed[i],pos[i]);
}

void emit_integrals() {
    Random rng(361520459ULL);
    std::cout<<std::setprecision(17);
    for(int k=0;k<14;++k) {
        std::array<Q,4> u{}, pole{}, staples{};
        std::array<double,4> mod{};
        for(int e=0;e<4;++e) {
            u[e]=rng.haar();pole[e]=rng.haar();
            mod[e]=(k==0 || (k+e)%7==0)?0.:rng.uniform()*11.4;
        }
        const auto path=local_tile::detours(u);
        for(int e=0;e<4;++e)for(int i=0;i<4;++i)
            staples[e][i]=path[e][i]+pole[e][i]*mod[e]/beta;
        const auto tile=local_tile::tile(u,staples,true);
        for(int axis:{0,1}) {
            auto direction=u;
            direction[axis]=pole[axis];direction[axis+2]=pole[axis+2];
            std::cout<<mod[axis]<<" "<<mod[axis+2]<<" "<<local_tile::face(direction)
                <<" "<<tile.axis[axis]<<"\n";
        }
    }
}
}

int main() {
    geometry();
    emit_integrals();
}
