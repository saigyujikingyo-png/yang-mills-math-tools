// All transitions, RNG streams, and the Wilson staple convention come from the pinned reader.
#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"
#include <string>

namespace weak_plane {
using namespace prefix34;
using Pair=std::array<double,2>;
using Sym=std::array<double,3>;
using Planes=std::vector<Pair>;
using Row34=std::array<double,28>;
constexpr double subtract=1.25;
constexpr int dchar=16;
using Weight=std::array<double,dchar+3>;

Weight weights() {
    Weight c{};
    c[0]=1;
    double r=0;
    for(int n=36;n>=1;--n){
        r=beta/(2*(n+1)+beta*r);
        if(n<=dchar+2)c[n]=r;
    }
    for(int n=1;n<=dchar+2;++n)c[n]*=c[n-1]*(n+1.)/n;
    return c;
}
const Weight tilt=weights();

Sym xy(const Pair& a,const Pair& b) {
    return {a[0]*b[0],(a[0]*b[1]+a[1]*b[0])*.5,a[1]*b[1]};
}
template<size_t K> void accum(Row34& out,int at,const std::array<double,K>& what,double scale) {
    for(size_t j=0;j<K;++j)out.at(at+int(j))+=scale*what[j];
}

Pair four(const std::array<Q,4>& e,bool verify) {
    std::array<double,4> norm{};
    double prod=1;
    for(int i=0;i<4;++i){norm[i]=std::sqrt(dot(e[i],e[i]));prod*=norm[i];}
    const double co=prod>0?dot(mul(e[0],e[1]),mul(e[2],e[3]))/prod:0;
    std::array<double,4> next{};
    std::array<double,dchar+1> multi{};
    for(int j=36;j>=1;--j){
        double term=1;
        for(int i=0;i<4;++i){
            const double r=beta*norm[i];
            next[i]=r/(2*(j+1)+r*next[i]);
            term*=next[i];
        }
        if(j<=dchar)multi[j]=term;
    }
    double prev=0,cur=1,rad=1,den=1,mean=tilt[1]/2,second=(tilt[0]+tilt[2])/4;
    for(int j=1;j<=dchar;++j){
        const double q=2*co*cur-prev;
        prev=cur;cur=q;rad*=multi[j];
        const double b=q*rad;
        den+=tilt[j]*b;
        mean+=(tilt[j-1]+tilt[j+1])*b/2;
        second+=((j>=2?tilt[j-2]:0)+2*tilt[j]+tilt[j+2])*b/4;
    }
    const double x=mean/den,y=second/den;
    if(!(den>.01 && y>=x*x-2e-13 && y<=1+2e-13))throw std::logic_error("four-link second moment");
    if(verify && std::abs(x-local::conditional(e[0],e[1],e[2],e[3]))>4e-13)
        throw std::logic_error("first character does not match the frozen four-link integral");
    return {x,y-subtract*x};
}
struct Face {
    int a,b,d,c,chosen;
    Face(const Geometry& g,int t,int site,int k) {
        const int right=g.right[site][k], up=g.right[site][2];
        a=spatial_edge(g,t,site,k); b=spatial_edge(g,t,right,2);
        d=spatial_edge(g,t,site,2); c=spatial_edge(g,t,up,k);
        chosen=((site%g.l+(site/g.l)%g.l)%2==0)?d:b;
    }
};
Q grad_on_color(const Field& f,const Face& e) {
    return e.chosen==e.d?mul(mul(f[e.a],f[e.b]),inverse(f[e.c])):
                          mul(inverse(f[e.a]),mul(f[e.d],f[e.c]));
}
Pair color(const Field& f,const Face& e,const local::Link& link) {
    const double ss=dot(link.h,link.h),y=dot(grad_on_color(f,e),link.h);
    const double x=link.scale*y,trans=link.scale/beta;
    const double sq=trans+(ss>0?(1-4*trans)*y*y/ss:0.);
    return {x,sq-subtract*x};
}
void prepare(const Field& f,const Face& e,const std::vector<local::Link>& tabs,
             Pair& raw,Pair& integral,Pair& col,int sign,bool verify) {
    Q ab=mul(f[e.a],f[e.b]),dc=mul(f[e.d],f[e.c]);double u=dot(ab,dc);
    const std::array<Q,4> forces={minus(tabs[e.a].h,mul(dc,inverse(f[e.b]))),
        minus(tabs[e.b].h,mul(inverse(f[e.a]),dc)),minus(tabs[e.d].h,mul(ab,inverse(f[e.c]))),
        minus(tabs[e.c].h,mul(inverse(f[e.d]),ab))};
    auto cond=four(forces,verify);auto one=color(f,e,tabs[e.chosen]);
    raw[0]+=sign*u;raw[1]+=sign*(u*u-subtract*u);
    for(int i=0;i<2;++i){integral[i]+=sign*cond[i];col[i]+=sign*one[i];}
}
Planes branch_planes(const Geometry& g,const Lattice& box,const Field& f,const std::vector<Cut>& cuts){
    Planes out(cuts.size());
    for(size_t i=0;i<cuts.size();++i){
        const auto cut=cuts[i];
        for(int xy=0;xy<g.l*g.l;++xy) for(int k=0;k<2;++k){
            const Face e(g,cut.time,cut.z*g.l*g.l+xy,k);
            auto val=color(f,e,staple(box,f,e.chosen));
            for(int j=0;j<2;++j)out[i][j]+=(k==0?1.:-1.)*val[j]/g.l;
        }
    }
    return out;
}
Sym distinct(const std::array<Planes,branches>& v) {
    Sym out{};const int n=v[0].size();
    for(int i=0;i<n;++i)for(int b=0;b<branches;++b)for(int a=0;a<b;++a) {
        const auto s=xy(v[a][i],v[b][i]);
        for(int j=0;j<3;++j)out[j]+=s[j]*2/(n*branches*(branches-1));
    }
    return out;
}
Row34 read(const Geometry& g,const Lattice& box,const Field& f,int id,int frame,U64 seed,bool paths=true){
    Row34 out{};const int l=g.l;
    Planes raw(nt*l),full(nt*l),col(nt*l);
    std::vector<double> mom(nt),orig(nt);
    std::vector<local::Link> tabs(f.size());
    for(int n=0;n<nt*g.v;++n)for(int j=1;j<4;++j)tabs[4*n+j]=staple(box,f,4*n+j);
    for(int t=0;t<nt;++t)for(int site=0;site<g.v;++site){
        const int pos=t*l+site/(l*l);
        Pair p{},q{},c{};
        for(int k=0;k<2;++k)prepare(f,Face(g,t,site,k),tabs,p,q,c,1-2*k,id==0&&frame==0&&site==0);
        for(int k=0;k<2;++k){
            raw[pos][k]+=p[k]/l;full[pos][k]+=q[k]/l;col[pos][k]+=c[k]/l;
        }
        mom[t]+=q[0]/g.root;orig[t]+=p[0]/g.root;
    }
    for(int t=0;t<nt;++t){
        for(int j=0;j<3;++j)out[4+j]+=mom[t]*mom[wrap(t+2+j,nt)]/nt;
        for(int z=0;z<l;++z){
            const int i=t*l+z,mirror=t*l+wrap(z-3,l);
            accum(out,7,xy(raw[i],raw[i]),1./(nt*l));
            accum(out,10,xy(col[i],col[i]),1./(nt*l));
            accum(out,19,xy(col[i],col[mirror]),1./(nt*l));
            for(int j=0;j<2;++j){
                const int a=wrap(t-1-j,nt),b=wrap(t+1+j,nt);
                for(int k=0;k<2;++k){
                    const double v=(mom[a]+mom[b])/2;
                    // At adjacent times integrate only the target; both supports may share an electric square.
                    out[2*k+j]+=(j==0?raw[i][k]:full[i][k])*v/(nt*l);
                    out[22+2*k+j]+=raw[i][k]*(orig[a]+orig[b])/(2*nt*l);
                }
            }
            out[26]+=raw[i][1]*(mom[wrap(t-2,nt)]+mom[wrap(t+2,nt)])/(2*nt*l);
        }
        out[27]+=orig[t]*orig[wrap(t+2,nt)]/nt;
    }
    if(!paths)return out;
    const auto cuts=positions(l,id,frame);
    std::array<Planes,branches> short_view,long_view;
    for(int b=0;b<branches;++b){
        Random rng(mix(seed+10000ULL*frame+16+b));
        Field y=f;
        for(int i=0;i<2;++i)sweep(g,box,y,cuts,true,rng);
        {
            Field thin=y;
            for(int i=0;i<2;++i)sweep(g,box,thin,cuts,false,rng);
            short_view[b]=branch_planes(g,box,thin,cuts);
        }
        Random continuation(mix(seed+10000ULL*frame+64+b));
        for(int i=0;i<4;++i)sweep(g,box,y,cuts,true,continuation);
        for(int i=0;i<2;++i)sweep(g,box,y,cuts,false,continuation);
        if(id==0 && frame==0 && b==0)check_support(g,f,y,cuts,true);
        long_view[b]=branch_planes(g,box,y,cuts);
    }
    accum(out,13,distinct(short_view),1);accum(out,16,distinct(long_view),1);
    return out;
}
}

int main(int argc,char** argv){
    using namespace weak_plane;
    if(argc==2 && std::string(argv[1])=="--check"){test_geometry();return 0;}
    if(argc==2 && std::string(argv[1])=="--moments"){
        std::array<Q,4> e{};
        while(std::cin>>e[0][0]){
            for(int j=1;j<16;++j)if(!(std::cin>>e[j/4][j%4]))return 5;
            const auto z=four(e,true);
            std::cout.precision(17);std::cout<<z[0]<<' '<<z[1]+subtract*z[0]<<'\n';
        }
        return 0;
    }
    if(argc!=8 && argc!=9)return 2;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    const int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    if((l!=4 && l!=6)||id<0||frames<=0||warm<0||stride<=0)return 2;
    const U64 shift=1000000007ULL*l+1000003ULL*id;
    Random rng(std::stoull(argv[6])+shift);
    Geometry g(l);Lattice box(l,nt,true);Field f=box.initialize(rng,id%2);
    for(int i=0;i<warm;++i)box.sweep(f,beta,rng);
    for(int j=0;j<frames;++j){
        for(int i=0;i<stride;++i)box.sweep(f,beta,rng);
        local::emit(read(g,box,f,id,j,std::stoull(argv[7])+shift,argc==8));
    }
    return std::cout.good()?0:3;
}
