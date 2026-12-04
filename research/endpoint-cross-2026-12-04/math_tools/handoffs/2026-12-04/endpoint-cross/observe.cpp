// Four equally spaced complete slices of the ordinary Wilson time circle.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"
#include <iomanip>
#include <string>

namespace {
using boundary::Field;
struct Site {
    double m, g, a, b;
    int sign;
};
struct Geometry {
    int l, v, n, q;
    std::vector<std::array<int,3>> next;
    Geometry(int side,int width):l(side),v(l*l*l),n(8*width),q(width),next(v) {
        for(int x=0;x<v;++x) {
            int step=1;
            for(int d=0;d<3;++d) {
                next[x][d]=x+step*(x/step%l==l-1?1-l:1);
                step*=l;
            }
        }
    }
    int time(int t) const {return (t+n)%n;}
    const Q& edge(const Field& f,int t,int x,int d) const {return f[4*(t*v+x)+1+d];}
    double plaquette(const Field& f,int t,int x,int i,int j) const {
        return dot(mul(edge(f,t,x,i),edge(f,t,next[x][i],j)),
                   mul(edge(f,t,x,j),edge(f,t,next[x][j],i)));
    }
    double rect(const Field& f,int t,int x,int i,int j) const {
        int a=next[x][i],b=next[a][i],c=next[x][j];
        Q lhs=mul(mul(edge(f,t,x,i),edge(f,t,a,i)),edge(f,t,b,j));
        Q rhs=mul(mul(edge(f,t,x,j),edge(f,t,c,i)),edge(f,t,next[c][i],i));
        return dot(lhs,rhs);
    }
    Site reader(const Field& f,int t,int x) const {
        const int y=next[x][2];
        const double u=plaquette(f,t,y,0,2),w=plaquette(f,t,y,1,2);
        const double up=plaquette(f,t,next[y][1],0,2),wp=plaquette(f,t,next[y][0],1,2);
        return {u-w,((1-u)*(1-up)-(1-w)*(1-wp))/4,(u+w)/2,(u-w)/2,
                rect(f,t,x,0,1)>=rect(f,t,x,1,0)?1:-1};
    }
    using Row=std::array<double,23>;
    Row frame(const Field& field) const {
        Row out{};
        auto id=paired::field_id(field);out[0]=id[0];out[1]=id[1];
        std::vector<Site> sites(n*v);
        std::vector<double> M(n,0);
        const double root=std::sqrt(static_cast<double>(v));
        for(int t=0;t<n;++t) for(int x=0;x<v;++x) {
            Site val=reader(field,t,x);
            sites[t*v+x]=val; M[t]+=val.m/root;
        }
        const std::array<double,3> c{1./256,-11./64,1.};
        const double weight=1./(n*v);
        for(int t=0;t<n;++t) {
            const int y=time(t+q);
            double plus=0,minus=0;
            if(q==16) {
                for(int j=1;j<=3;++j) {
                    plus+=c[j-1]*M[time(y+4*j)];
                    minus+=c[j-1]*M[time(y-4*j)];
                }
                out[21]+=(plus-M[y]/64)*(minus-M[y]/64)/n;
                out[22]+=plus*minus/n;
            }
            for(int x=0;x<v;++x) {
                auto at=[&](int t0)->const Site& {return sites[time(t0)*v+x];};
                const Site &a=at(t),&b=at(t+2*q),&d=at(t+4*q),&e=at(t+6*q),&center=at(y);
                double score=((a.a-d.a)*(b.b-e.b)+(a.b-d.b)*(b.a-e.a))/8;
                bool agree=center.sign==at(t+3*q).sign && center.sign==at(t+5*q).sign
                         && center.sign==at(t+7*q).sign;
                double local_path=0;
                if(q==16) for(int j=1;j<=3;++j)
                    local_path+=c[j-1]*(at(y+4*j).m+at(y-4*j).m)/2;
                std::array<double,8> vals{1,score*score,score*center.m,score*center.g,
                    score*M[y],score*(a.b+b.b),score*local_path,score*(plus+minus)/2};
                for(int i=0;i<8;++i) {
                    out[2+i]+=weight*vals[i];
                    if(agree) out[10+i]+=weight*vals[i];
                }
                out[18]+=weight*center.m*center.m;out[19]+=weight*center.g*center.g;
            }
            out[20]+=M[y]*M[y]/n;
        }
        return out;
    }
};
void audit() {
    for(int l: {4,6}) {
        Geometry geo(l,4);
        boundary::Lattice box(l,geo.n,true);
        Random rnd(21483);
        auto f=box.initialize(rnd,true),ga=f;
        std::vector<Q> u(geo.n*geo.v);
        for(Q& v:u) v=rnd.haar();
        for(int t=0;t<geo.n;++t) for(int x=0;x<geo.v;++x) for(int d=0;d<4;++d) {
            int s=t*geo.v+x;
            int dest=d==0?geo.time(t+1)*geo.v+x:t*geo.v+geo.next[x][d-1];
            ga[4*s+d]=mul(mul(u[s],f[4*s+d]),inverse(u[dest]));
        }
        auto a=geo.frame(f),b=geo.frame(ga);
        for(int i=2;i<23;++i) if(std::abs(a[i]-b[i])>2e-13) throw std::logic_error("gauge");
        if(std::max(std::abs(a[7]),std::abs(a[15]))>2e-16) throw std::logic_error("additive");
        Field inter=f;
        for(int t=0;t<geo.n;++t) for(int x=0;x<geo.v;++x) {
            int swapped=(x/(l*l))*l*l+(x%l)*l+x/l%l;
            for(int d=0;d<4;++d) inter[4*(t*geo.v+x)+d]=
                f[4*(t*geo.v+swapped)+(d==1?2:(d==2?1:d))];
        }
        for(int t=0;t<geo.n;++t) for(int x=0;x<geo.v;++x) {
            int swapped=(x/(l*l))*l*l+(x%l)*l+x/l%l;
            Site a0=geo.reader(inter,t,x),b0=geo.reader(f,t,swapped);
            if(std::abs(a0.m+b0.m)>1e-13 || std::abs(a0.g+b0.g)>1e-13 || a0.sign!=-b0.sign)
                throw std::logic_error("rotation");
        }
    }
}
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--audit") {audit();return 0;}
    if(argc!=8) return 2;
    const int l=std::stoi(argv[1]),q=std::stoi(argv[2]),ch=std::stoi(argv[3]);
    const int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]),frames=std::stoi(argv[6]);
    if((l!=4&&l!=6)||(q!=4&&q!=16)||ch<0||ch>=12||warm<0||stride<1||frames<1) return 2;
    Geometry geo(l,q);
    boundary::Lattice box(l,geo.n,true);
    Random rng(std::stoull(argv[7])+paired::stream_offset(l,ch)+4789307959ULL*q);
    Field field=box.initialize(rng,ch%2);
    for(int k=0;k<warm;++k) box.sweep(field,2.299188,rng);
    for(int n=0;n<frames;++n) {
        for(int k=0;k<stride;++k) box.sweep(field,2.299188,rng);
        auto data=geo.frame(field);
        std::cout.write(reinterpret_cast<const char*>(data.data()),sizeof(data));
    }
    return std::cout.good()?0:3;
}
