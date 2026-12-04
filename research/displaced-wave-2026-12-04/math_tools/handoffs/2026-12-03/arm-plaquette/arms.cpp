// Observers on pinned Wilson streams. Write raw doubles to stdout, never touch the main RNG.
#include "z2-frozen-engine.hpp"
#include "star.hpp"
namespace local {
constexpr int deg=16, depth=32;
using SliceRead=std::array<std::array<double,6>,3>;
using Series=std::array<SliceRead,nt>;
using Products=std::array<double,deg+2>;
struct Link {Q h; double scale;};
double single(double ss) {
    double y=0;
    for(int k=depth;k>=1;--k)y=ss/(2*(k+1)+y);
    // y=r I2(r)/I1(r). For r=0 the su(2) mean is zero.
    return ss==0?beta*.25:beta*y/ss;
}
Products coeff(double r){
    Products c{};c[0]=1;
    double a=0;
    for(int k=depth;k>=1;--k){
        a=r/(2*(k+1)+r*a);
        if(k<=deg+1)c[k]=a;
    }
    double v=1;
    for(int k=1;k<=deg+1;k++){v*=c[k];c[k]=(k+1)*v;}
    return c;
}
const Products central=coeff(beta);
double conditional(const Q& w,const Q& x,const Q& y,const Q& z){
    // Integrate a,b,d,c, with f=Re(a b (d c)^*). Five-staple fields.
    double rw=std::sqrt(dot(w,w)),rx=std::sqrt(dot(x,x)),ry=std::sqrt(dot(y,y)),rz=std::sqrt(dot(z,z));
    double r=rw*rx*ry*rz;
    if(r==0)return .5*central[1];
    double v=dot(mul(w,x),mul(y,z))/r;
    double a=0,b=0,c=0,d=0;
    rw*=beta;rx*=beta;ry*=beta;rz*=beta;
    Products h{};
    for(int j=depth;j>=1;--j){
        double k=2*(j+1);
        a=rw/(k+rw*a);b=rx/(k+rx*b);c=ry/(k+ry*c);d=rz/(k+rz*d);
        if(j<=deg)h[j]=a*b*c*d;
    }
    double p=0,q=1,t=1,den=1,num=central[1]*.5;
    for(int j=1;j<=deg;++j){
        double u=2*v*q-p;p=q;q=u;t*=h[j];
        den+=central[j]*u*t;
        num+=.5*(central[j-1]+central[j+1])*u*t;
    }
    if(!(den>.02 && std::abs(num)<den && std::abs(v)<1.00000001))throw std::logic_error("invalid conditional integral");
    return num/den;
}
Three read(const Field& f,const std::vector<Link>& tabs,int i,int j,int k,int l){
    const Q &a=f[i],&b=f[j],&d=f[k],&c=f[l];
    Q ab=mul(a,b),dc=mul(d,c);
    double m1=0;
    auto field=[&](int e,Q grad){
        const Link& o=tabs[e];m1+=dot(grad,o.h)*o.scale;
        for(int j=0;j<4;j++)grad[j]=o.h[j]-grad[j];
        return grad;
    };
    Q w=field(i,mul(dc,inverse(b))),x=field(j,mul(inverse(a),dc));
    Q y=field(k,mul(ab,inverse(c))),z=field(l,mul(inverse(d),ab));
    return {dot(ab,dc),m1/4,conditional(w,x,y,z)};
}
Series observe(const Geometry& g,const Lattice& box,const Field& f){
    Series out{};
    std::vector<Link> tab(f.size());
    for(size_t i=0;i<tab.size();i++){
        auto h=box.edge_staple(f,int(i));
        tab[i]={h,single(beta*beta*dot(h,h))};
    }
    for(int t=0;t<nt;t++){
        const int o=t*g.v,front=(t+1)%nt*g.v;
        std::array<Three,3> E{},B{};
        for(int i=0;i<g.v;i++){
            const int v=4*(o+i);
            for(int r=0;r<3;r++){
                int a=(r+1)%3,b=(r+2)%3;
                Three e=read(f,tab,v,4*(front+i)+r+1,v+r+1,4*(o+g.right[i][r]));
                Three m=read(f,tab,v+a+1,4*(o+g.right[i][a])+b+1,v+b+1,4*(o+g.right[i][b])+a+1);
                for(int j=0;j<3;j++){E[r][j]+=e[j];B[r][j]+=m[j];}
            }
        }
        for(int r=0;r<3;r++)for(int j=0;j<3;j++){
            out[t][r][j]=(E[r][j]-E[(r+1)%3][j])/g.root;
            out[t][r][j+3]=(B[(r+1)%3][j]-B[r][j])/g.root;
        }
    }
    return out;
}
template<class T> void emit(const T& a){
    std::cout.write(reinterpret_cast<const char*>(&a),sizeof(a));
}
}
#ifndef TEST_PLATE
int main(int argc,char**argv){
    if(argc!=4)return 2;
    int l=std::stoi(argv[1]),i=std::stoi(argv[2]),n=std::stoi(argv[3]);
    if((l!=4&&l!=6)||i<0||i>31||n<1||n>96)return 3;
    Geometry g(l);Lattice box(l,nt,true);
    Random rng(95383511820843ULL+1000000007ULL*l+1000003ULL*i);
    Field f=box.initialize(rng,i%2);
    for(int t=0;t<320;t++)box.sweep(f,beta,rng);
    for(int a=0;a<n;a++){
        for(int u=0;u<5;u++)box.sweep(f,beta,rng);
        StarLag cut(g,f);
        local::emit(cut.prob);
        local::emit(local::observe(g,box,f));
    }
    return 0;
}
#endif
