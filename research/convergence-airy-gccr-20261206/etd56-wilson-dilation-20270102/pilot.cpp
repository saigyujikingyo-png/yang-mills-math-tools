// Four-dimensional SU(2) Wilson periodic heat bath. One face and the first pair at opposite seams.
// Build with g++ -std=c++17 -O3 -ffp-contract=off pilot.cpp -o pilot
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <random>
#include <cstdlib>

using std::sqrt;
#ifdef SEED_BOX
constexpr int S=8;
#else
constexpr int S=4;
#endif
constexpr int L=4, V=L*S*S*S, burn=128, blocks=64, width=16;
constexpr double B=2.299188, tau=6.2831853071795864769;
struct Q {
    double a,x,y,z;
    Q adj() const {return {a,-x,-y,-z};}
    Q operator*(Q t) const {
        return {a*t.a-x*t.x-y*t.y-z*t.z, a*t.x+x*t.a+y*t.z-z*t.y,
                a*t.y+y*t.a+z*t.x-x*t.z, a*t.z+z*t.a+x*t.y-y*t.x};
    }
    Q operator+(Q t) const {return {a+t.a,x+t.x,y+t.y,z+t.z};}
    Q operator-(Q t) const {return *this+Q{-t.a,-t.x,-t.y,-t.z};}
    Q div(double v) const {return {a/v,x/v,y/v,z/v};}
    double dot(Q t) const {return a*t.a+x*t.x+y*t.y+z*t.z;}
    double norm() const {return sqrt(dot(*this));}
};
const Q I{1,0,0,0};
struct Draw {
    std::mt19937_64 g;
    double u(){return ((g()>>12)+.5)*0x1p-52;}
    Q haar(){
        double s=u(), p=tau*u(), q=tau*u();
        return {sqrt(s)*cos(p),sqrt(s)*sin(p),sqrt(1-s)*cos(q),sqrt(1-s)*sin(q)};
    }
    Q heat(Q h) {
        double n=h.norm(), z=B*n;
        if(z<1){
            for(;;){
                Q v=haar();
                if(u()<=exp(B*h.dot(v)-z)) return v;
            }
        }
        // y=1-scalar; Gamma(3/2, rate z) proposal, accept sqrt(1-y/2).
        for(;;){
            double c=cos(tau*u());
            double a=u();
            double b=u();
            double y=(-log(a)-c*c*log(b))/z;
            double v=u();
            if(y>=2 || v*v>1-.5*y) continue;
            double d=2*u()-1, p=tau*u(), r=sqrt(y*(2-y)), s=r*sqrt(1-d*d);
            return h.div(n)*Q{1-y,r*d,s*cos(p),s*sin(p)};
        }
    }
};

int up[V][4], dn[V][4];
void geometry(){
    for(int i=0;i<V;++i) for(int d=0,w=1;d<4;++d){
        const int edge=d==0?L:S;
        int t=i/w%edge;
        up[i][d]=i+(t==edge-1?1-edge:1)*w;
        dn[i][d]=i+(t==0?edge-1:-1)*w;
        w*=edge;
    }
}
struct Box {
    Q U[V][4];
    void init(bool hot,Draw &r){
        for(auto &row:U) for(Q &v:row) v=hot?r.haar():I;
    }
    Q path(int i,int m,int n,const Box &other) const {
        return U[i][n]*U[up[i][n]][m]*other.U[up[i][m]][n].adj();
    }
    Q staple(int i,int m) const {
        Q h{};
        for(int n=0;n<4;++n) if(n!=m){
            int t=dn[i][n];
            h=h+path(i,m,n,*this)+U[t][n].adj()*U[t][m]*U[up[t][m]][n];
        }
        return h;
    }
    void sweep(Draw &r){
        for(int i=0;i<V;++i) for(int m=0;m<4;++m) U[i][m]=r.heat(staple(i,m));
    }
    double sum() const {
        double w=0;
        for(int i=0;i<V;++i) for(int m=0;m<4;++m) for(int n=m+1;n<4;++n)
            w+=U[i][m].dot(path(i,m,n,*this));
        return w;
    }
};
// 2 I_1(z)/z, for 0 <= z <= 6 beta.
double D(double z){
    double a=z*z/4, t=1, s=1;
    for(int i=1;i<60;++i){
        t*=a/(i*(i+1));
        s+=t;
        if(t<1e-17*s) return s;
    }
    std::abort();
}
void check(){
    Draw r{std::mt19937_64(7256)};
    Box a,b; a.init(true,r); b.init(true,r);
    for(int t=0;t<32;++t){
        int i=(t*53)%V, m=t%4, n=(m+1)%4;
        Q old=a.U[i][m], next=r.haar(), h=a.staple(i,m);
        Q v=a.path(i,m,n,a), w=a.path(i,m,n,b);
        double x=a.sum(), y=x+old.dot(w-v);
        a.U[i][m]=next;
        double z=a.sum(), q=z+next.dot(w-v);
        assert(std::abs(z-x-(next-old).dot(h))<1e-10);
        assert(std::abs(q-y-(next-old).dot(h-v+w))<1e-10);
        Q loop=next*b.U[up[i][m]][n]*a.U[up[i][n]][m].adj()*a.U[i][n].adj();
        assert(std::abs(loop.a-next.dot(w))<1e-12);
    }
    assert(std::abs(D(0)-1)<1e-14);
}
struct Stats {
    double s=0, ss=0, hi=0;
    int count=0;
    void add(double x){s+=x; ss+=x*x; hi=std::max(hi,x); ++count;}
    double mean() const {return s/count;}
    double var() const {return std::max(0.,ss/count-mean()*mean());}
    double naive() const {return sqrt(var()/(count-1));}
};
void run(bool hot,uint64_t seed){
    Draw r{std::mt19937_64(seed)};
    Box a,b; a.init(hot,r); b.init(hot,r);
    Stats all[3], batch[3], diff[2], plaq, paired;
    double C=D(B);
    for(int t=-burn;t<0;++t){a.sweep(r); b.sweep(r);}
    for(int t=0;t<blocks;++t){
        Stats block[3], opposite;
        for(int s=0;s<width;++s){
            a.sweep(r); b.sweep(r);
            double contrast[V];
            plaq.add((a.sum()+b.sum())/(12*V));
            for(int i=0;i<V;++i){
                Q u=a.U[i][0], h=a.staple(i,0);
                Q v=a.path(i,0,1,a), w=a.path(i,0,1,b);
                assert(std::abs(u.norm()-1)<1e-10 && std::abs(w.norm()-1)<1e-10);
                double base=D(B*h.norm());
                double val[]={exp(B*u.dot(w-v)), D(B*(h-v+w).norm())/base,
                              C*D(B*(h-v).norm())/base};
                Q hb=b.staple(i,0), vb=b.path(i,0,1,b);
                double other=C*D(B*(hb-vb).norm())/D(B*hb.norm());
                contrast[i]=val[2]-other;
                for(int l=0;l<3;++l){
                    assert(val[l]>0 && val[l]<=exp(2*B)+1e-10);
                    all[l].add(val[l]); block[l].add(val[l]);
                }
            }
            for(int i=0;i<V;++i){
                int j=up[up[i][0]][0];
                opposite.add(0.5*contrast[i]*contrast[j]);
            }
        }
        paired.add(opposite.mean());
        for(int l=0;l<3;++l) batch[l].add(block[l].mean());
        for(int l=0;l<2;++l) diff[l].add(block[l].mean()-block[l+1].mean());
    }
    std::printf("%s seed=%llu mean_w=%.8f N=%d\n",hot?"hot":"cold",
                (unsigned long long)seed,plaq.mean(),all[0].count);
    for(int l=0;l<3;++l){
        const char *label[]={"direct","anchor","anchor+Haar"};
        double z=all[l].mean(), cv2=all[l].var()/(z*z);
        std::printf("  %s r=%.8f sd=%.8f max=%.6f ESS/N=%.6f batchSE=%.8f p=%.8f\n",
          label[l],z,sqrt(all[l].var()),all[l].hi,1/(1+cv2),batch[l].naive(),z/(1+z));
    }
    std::printf("  antipodal covariance=%.9f batchSE=%.9f L00_plug=%.9f\n",
        paired.mean(),paired.naive(),std::log1p(paired.mean()/(all[2].mean()*all[2].mean())));
    for(int l=0;l<2;++l)
        std::printf("  paired diff%d=%.8f batchSE=%.8f\n",l,diff[l].mean(),diff[l].naive());
}
int main(){
    geometry(); check();
    std::printf("j=%d space=%d beta=%.6f burn=%d blocks=%d width=%d, 32 action checks\n",
                L,S,B,burn,blocks,width);
    run(false,560001); run(true,560002);
}
