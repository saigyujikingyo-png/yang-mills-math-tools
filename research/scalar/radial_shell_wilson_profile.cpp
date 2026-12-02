// Compact four-dimensional hypercube observables on ordinary periodic Wilson fields.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <fstream>

namespace radial {
using boundary::Field;
using Coord=std::array<int,4>;
struct Grid {
    int n,v;std::vector<Coord> plus,minus;
    explicit Grid(int side):n(side),v(n*n*n*n),plus(v),minus(v){
        for(int s=0;s<v;++s){auto x=coords(s);for(int d=0;d<4;++d){auto y=x;y[d]++;plus[s][d]=index(y);y=x;y[d]--;minus[s][d]=index(y);}}
    }
    int mod(int x)const{return (x%n+n)%n;}
    int index(Coord p)const{return mod(p[1])+n*(mod(p[2])+n*(mod(p[3])+n*mod(p[0])));}
    Coord coords(int s)const{return {s/(n*n*n),s%n,(s/n)%n,(s/(n*n))%n};}
};

struct Paths {
    std::array<std::array<int,4>,16> index{};std::array<int,32> vertex{},axis{};
    struct Staple {int a,b,c;bool back;};
    std::array<std::array<Staple,3>,32> strokes{};std::array<Coord,24> faces{};
    Paths(){
        int count=0;for(int v=0;v<16;++v)for(int d=0;d<4;++d)if(!(v&(1<<d))){index[v][d]=count;vertex[count]=v;axis[count++]=d;}
        for(int e=0;e<32;++e){int v=vertex[e],d=axis[e],k=0;
            for(int j=0;j<4;++j)if(j!=d){bool back=v&(1<<j);int g=back?v^(1<<j):v;
                strokes[e][k++]={index[g][j],index[v^(1<<j)][d],index[g|(1<<d)][j],back};}
        }
        int k=0;for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)for(int v=0;v<16;++v)if(!(v&((1<<i)|(1<<j))))
            faces[k++]={index[v][i],index[v|(1<<i)][j],index[v][j],index[v|(1<<j)][i]};
    }
    using Local=std::array<Q,32>;
    double energy(const Local& a)const{
        double total=0;for(auto p:faces)total+=dot(mul(a[p[0]],a[p[1]]),mul(a[p[2]],a[p[3]]));return 1-total/24;
    }
    void smooth(const Local& a,Local& f)const{
        for(int e=0;e<32;++e){Q h=a[e];for(double& x:h)x*=4;
            for(auto p:strokes[e]){Q u=p.back?mul(mul(inverse(a[p.a]),a[p.b]),a[p.c]):mul(mul(a[p.a],a[p.b]),inverse(a[p.c]));
                for(int k=0;k<4;++k)h[k]+=u[k];}
            // The four old-link weights dominate the three unit staples.
            f[e]=normalized(h);
        }
    }
};

class Observer {
    const Grid& fine;const Grid block;int factor;Paths paths;
    std::array<std::vector<std::array<int,16>>,2> sites;
public:
    Observer(const Grid& native,int h):fine(native),block(native.n/h),factor(h){
        for(int size=1;size<=2;++size){auto& t=sites[size-1];t.resize(block.v);
            for(int s=0;s<block.v;++s){t[s][0]=s;for(int v=1;v<16;++v){int d=__builtin_ctz(v),p=t[s][v^(1<<d)];for(int k=0;k<size;++k)p=block.plus[p][d];t[s][v]=p;}}}
    }
    template<class Real=float>std::vector<Real> mark(const Field& f,Coord offset)const{
        Field one(4*block.v),two(one.size());
        for(int s=0;s<block.v;++s){auto x=block.coords(s);for(int d=0;d<4;++d)x[d]=factor*x[d]+offset[d];int p=fine.index(x);
            for(int d=0;d<4;++d)one[4*s+d]=factor==1?f[4*p+d]:mul(f[4*p+d],f[4*fine.plus[p][d]+d]);}
        for(int s=0;s<block.v;++s)for(int d=0;d<4;++d)two[4*s+d]=mul(one[4*s+d],one[4*block.plus[s][d]+d]);
        std::vector<Real> out(3*block.v);
        for(int k=0;k<2;++k){const auto& line=k?two:one;
            for(int s=0;s<block.v;++s){Paths::Local raw,smooth;
                for(int e=0;e<32;++e)raw[e]=line[4*sites[k][s][paths.vertex[e]]+paths.axis[e]];
                if(k==0)out[2*block.v+s]=paths.energy(raw);
                paths.smooth(raw,smooth);out[k*block.v+s]=paths.energy(smooth);
            }
        }
        return out;
    }
};

void checks(){
    Random rng(191037381);double gauge_err=0.,ref_err=0.,perm_err=0.,shift_err=0.,face_err=0.;
    for(int h:{1,2}){Grid fine(4*h),coarse(4);Observer obs(fine,h);boundary::Lattice box(fine.n,fine.n,true);auto f=box.initialize(rng,true);
        Field gf(f.size()),rf(f.size()),pf(f.size()),tf(f.size());std::vector<Q> g(fine.v);for(auto& q:g)q=rng.haar();
        for(int s=0;s<fine.v;++s){auto p=fine.coords(s),r=p,sw=p;r[0]=-r[0];std::swap(sw[0],sw[2]);int rs=fine.index(r),ps=fine.index(sw);int ts=s;for(int a=0;a<h;++a)ts=fine.plus[ts][1];
            for(int d=0;d<4;++d){gf[4*s+d]=mul(mul(g[s],f[4*s+d]),inverse(g[fine.plus[s][d]]));
                rf[4*s+d]=d?f[4*rs+d]:inverse(f[4*fine.minus[rs][0]]);pf[4*s+d]=f[4*ps+(d==0?2:d==2?0:d)];tf[4*s+d]=f[4*ts+d];}}
        auto a=obs.mark<double>(f,{}),ga=obs.mark<double>(gf,{}),ra=obs.mark<double>(rf,{}),pa=obs.mark<double>(pf,{}),ta=obs.mark<double>(tf,{});
        for(int k=0;k<3;++k)for(int s=0;s<coarse.v;++s){int base=k*coarse.v;auto p=coarse.coords(s),r=p,sw=p;r[0]=-r[0]-(k==1?2:1);std::swap(sw[0],sw[2]);
            gauge_err=std::max(gauge_err,std::abs(double(a[base+s])-ga[base+s]));ref_err=std::max(ref_err,std::abs(double(ra[base+s])-a[base+coarse.index(r)]));
            perm_err=std::max(perm_err,std::abs(double(pa[base+s])-a[base+coarse.index(sw)]));shift_err=std::max(shift_err,std::abs(double(ta[base+s])-a[base+coarse.plus[s][1]]));}
        if(h==1){double theta=0.;for(int s=0;s<fine.v;++s)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)
                theta+=1-dot(mul(f[4*s+i],f[4*fine.plus[s][i]+j]),mul(f[4*s+j],f[4*fine.plus[s][j]+i]));
            double avg=0;for(int s=0;s<fine.v;++s)avg+=a[2*fine.v+s];face_err=std::abs(avg/fine.v-theta/(6*fine.v));}
    }
    std::cout<<std::setprecision(13)<<"gauge "<<gauge_err<<" time_reflection "<<ref_err<<" time_space_permutation "<<perm_err<<" translation "<<shift_err<<" Wilson_mean "<<face_err<<'\n';
    if(std::max({gauge_err,ref_err,perm_err,shift_err,face_err})>2e-12)throw std::logic_error("physical cube audits");
}

void archive(const std::string& path){
    Grid cube(12);int v=6*12*12*12;std::vector<std::array<float,4>> raw(4*v);std::ifstream in(path,std::ios::binary);
    if(!in.read(reinterpret_cast<char*>(raw.data()),raw.size()*sizeof(raw[0]))||in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("short rectangular snapshot");
    Field f(4*cube.v);for(int s=0;s<cube.v;++s)for(int d=0;d<4;++d){const auto& a=raw[4*(s%v)+d];for(int j=0;j<4;++j)f[4*s+d][j]=a[j];}
    auto data=Observer(cube,1).mark(f,{});std::cout.write(reinterpret_cast<const char*>(data.data()),data.size()*sizeof(float));
}

void run(int L,int c,bool bench){
    if((L!=12&&L!=16&&L!=24)||c<0||c>11)throw std::invalid_argument("physical box or chain");
    int h=L==24?2:1,n=L/h,ngrid=h==2?2:1;bool slow=c%4>=2;
    int warm=bench?2:(h==1?(slow?768:512):(slow?1152:768));int records=bench?2:(h==1?192:128);
    double beta=h==1?2.299188:2.510363;std::uint64_t seed=633014278880917ULL+472193843ULL*L+92011793ULL*c;
    Random heat(seed),offset_rng(seed+648823716091ULL);boundary::Lattice box(L,L,true);Grid native(L);Observer obs(native,h);auto f=box.initialize(heat,c%2);
    std::cerr<<"sweep,spatial_plaquette\n"<<std::setprecision(14);
    for(int t=1;t<=warm;++t){box.sweep(f,beta,heat);if(t%128==0){auto trace=box.magnetic(f);double v=0.;for(auto u:trace)v+=u;std::cerr<<t<<','<<v/L<<'\n';}}
    for(int b=0;b<records;++b){for(int j=0;j<4;++j)box.sweep(f,beta,heat);Coord o0{},o1{};
        if(h==2){for(int d=0;d<4;++d)o0[d]=int(h*offset_rng.uniform());o1[0]=o0[0];for(int d=1;d<4;++d)o1[d]=int(h*offset_rng.uniform());}
        std::array<float,9> meta{};meta[0]=b;for(int d=0;d<4;++d){meta[1+d]=o0[d];meta[5+d]=o1[d];}std::cout.write(reinterpret_cast<const char*>(meta.data()),sizeof(meta));
        for(int g=0;g<ngrid;++g){auto field=obs.mark(f,g?o1:o0);if(int(field.size())!=3*n*n*n*n)throw std::logic_error("missing field");
            std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(float));}
    }
    if(!std::cout)throw std::runtime_error("incomplete raw stream");
}
}

#ifndef YM_RADIAL_PROFILE_NO_MAIN
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check")radial::checks();
    else if(argc==3&&std::string(argv[1])=="archive")radial::archive(argv[2]);
    else if(argc==4&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"))radial::run(std::stoi(argv[2]),std::stoi(argv[3]),std::string(argv[1])=="bench");
    else throw std::invalid_argument("check, archive rectangular.f32 or run/bench side chain");
}
#endif
