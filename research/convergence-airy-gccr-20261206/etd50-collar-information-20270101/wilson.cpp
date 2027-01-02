// J2 finite-volume diagnostic. No inference about thermalization or continuum.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
using namespace std;

struct Q {
    double a=0,b=0,c=0,d=0;
    Q bar() const {return {a,-b,-c,-d};}
    Q operator+(Q v) const {return {a+v.a,b+v.b,c+v.c,d+v.d};}
    Q operator-(Q v) const {return *this+v*(-1.);}
    Q operator*(double s) const {return {a*s,b*s,c*s,d*s};}
    Q operator*(Q v) const {
        return {a*v.a-b*v.b-c*v.c-d*v.d, a*v.b+b*v.a+c*v.d-d*v.c,
                a*v.c+c*v.a+d*v.b-b*v.d, a*v.d+d*v.a+b*v.c-c*v.b};
    }
    double dot(Q v) const {return a*v.a+b*v.b+c*v.c+d*v.d;}
    double sq() const {return dot(*this);}
    Q unit() const {return *this*(1/sqrt(sq()));}
};
struct RNG {
    mt19937_64 engine;
    normal_distribution<double> gauss;
    explicit RNG(unsigned long long seed):engine(seed){}
    double u(){return generate_canonical<double,53>(engine);}
    double g(){return gauss(engine);}
    Q noise(){return {g(),g(),g(),g()};}
    Q draw(Q h){
        const double r=sqrt(h.sq());
        if(r<1){
            for(;;){
                Q q=noise().unit();
                if(u()<=exp(q.dot(h)-r))return q;
            }
        }
        for(;;){
            double x=g(),y=g(),z=g(),w=(x*x+y*y+z*z)/(2*r);
            if(w>2 || u()>sqrt(1-w/2))continue;
            Q t=Q{0,g(),g(),g()}.unit()*sqrt(w*(2-w));
            t.a=1-w;
            return (h*(1/r))*t;
        }
    }
};
using Record=vector<Q>;

struct Lattice {
    int side,b,V,m,N;
    double beta;
    RNG rng;
    vector<array<int,4>> up,dn;
    vector<Q> links,src;
    vector<double> timebeta;
    vector<int> cuts;
    Lattice(int s,int half,double coupling,bool split,unsigned long long seed,bool hot)
        :side(s),b(half),V(s*s*s),m(3*V),N(4*b*V),beta(coupling),rng(seed),
         up(N),dn(N),links(4*N),src(4*N),timebeta(N,beta) {
        assert(s>=4 && b>=2 && beta>0);
        for(int v=0;v<N;v++){
            int stride=1;
            for(int mu=0;mu<4;mu++){
                int period=mu<3?s:(split?2:4)*b;
                up[v][mu]=v+stride*((v/stride)%period==period-1?1-period:1);
                dn[up[v][mu]][mu]=v;
                stride*=s;
                links[4*v+mu]=(hot&&!frozen(v,mu))?rng.noise().unit():Q{1,0,0,0};
            }
            if(frozen(v,3))cuts.push_back(v);
        }
        assert(int(cuts.size())==4*V);
        for(int v=0;v<N;v++)for(int i=0;i<4;i++)assert(up[dn[v][i]][i]==v);
    }
    bool frozen(int v,int mu) const {return mu==3 && (v/V)%b==0;}
    Q L(int v,int mu) const{return links[4*v+mu];}
    double weight(int v,int mu,int nu) const{
        return max(mu,nu)==3?timebeta[v]:beta;
    }
    Q field(int v,int mu) const{
        Q h=src[4*v+mu];
        for(int nu=0;nu<4;nu++)if(nu!=mu){
            int w=dn[v][nu];
            h=h+(L(v,nu)*L(up[v][nu],mu)*L(up[v][mu],nu).bar())*weight(v,mu,nu);
            h=h+(L(w,nu).bar()*L(w,mu)*L(up[w][mu],nu))*weight(w,mu,nu);
        }
        return h;
    }
    void sweep(){
        for(int v=0;v<N;v++)for(int mu=0;mu<4;mu++)if(!frozen(v,mu))
            links[4*v+mu]=rng.draw(field(v,mu));
    }
    Record signal()const{
        Record y;
        y.reserve(4*m);
        for(int v:cuts)for(int i=0;i<3;i++)
            y.push_back(L(v,i)+L(up[v][3],i));
        return y;
    }
    void condition(const Record& obs,double u){
        assert(0<=u && u<=beta && int(obs.size())==4*m);
        fill(src.begin(),src.end(),Q{});
        int j=0;
        for(int v:cuts){
            timebeta[v]=beta-u;
            for(int i=0;i<3;i++,j++){
                src[4*v+i]=obs[j];
                src[4*up[v][3]+i]=obs[j];
            }
        }
    }
    double logweight(bool prior)const{
        double total=0;
        for(int v=0;v<N;v++)for(int i=0;i<4;i++){
            if(!prior)total+=L(v,i).dot(src[4*v+i]);
            for(int j=i+1;j<4;j++){
                Q loop=L(v,i)*L(up[v][i],j)*L(up[v][j],i).bar()*L(v,j).bar();
                total+=(prior?beta:weight(v,i,j))*loop.a;
            }
        }
        return total;
    }
    void check(const Record& obs,double u){
        auto y=signal();
        double rhs=logweight(true);
        for(size_t j=0;j<y.size();j++)rhs+=obs[j].dot(y[j])+u*(1-y[j].sq()/2);
        assert(abs(logweight(false)-rhs)<1.e-8);
        // Check the linear field for a simultaneous rotation at a cut vertex.
        int start=V*b;
        Q rot=Q{1,2,3,4}.unit();
        double diff=0;
        Q h;
        int j=0;
        for(int v:cuts)for(int i=0;i<3;i++,j++){
            Q z=obs[j];
            if(v==start){
                h=h+z*y[j].bar();
                diff+=z.dot(rot*y[j]-y[j]);
            }
            if(up[v][i]==start){
                h=h+z.bar()*y[j];
                diff+=z.dot(y[j]*rot.bar()-y[j]);
            }
        }
        assert(abs(diff-(rot.dot(h)-h.a))<1.e-9);
        for(int e=0;e<4*N;e+=29){
            if(frozen(e/4,e%4))continue;
            Q old=links[e], test=rng.noise().unit(), h=field(e/4,e%4);
            double base=logweight(false);
            links[e]=test;
            assert(abs(logweight(false)-base-(test-old).dot(h))<1.e-8);
            links[e]=old;
        }
    }
    // Integrate either endpoint's shared gauge orbit. Never mix two
    // conditional averages as if both endpoints were independent.
    Record orbital(const Record& y)const{
        vector<Q> H(N);
        int j=0;
        for(int v:cuts)for(int i=0;i<3;i++,j++){
            const Q z=src[4*v+i];
            H[v]=H[v]+z*y[j].bar();
            H[up[v][i]]=H[up[v][i]]+z.bar()*y[j];
        }
        for(int v:cuts){
            double r=sqrt(H[v].sq());
            double a=r<1.e-6 ? .25 : cyl_bessel_i(2,r)/(r*cyl_bessel_i(1,r));
            H[v]=H[v]*a;
        }
        Record ans(4*m);
        j=0;
        for(int v:cuts)for(int i=0;i<3;i++,j++){
            ans[j]=(H[v]*y[j]+y[j]*H[up[v][i]].bar())*.5;
            assert(isfinite(ans[j].sq()) && ans[j].sq()<=4.000001);
        }
        return ans;
    }
    array<Record,2> average(int burn,int keep){
        Record r(4*m),s(4*m);
        for(int k=0;k<burn+keep;k++){
            sweep();
            if(k<burn)continue;
            auto y=signal(), adj=orbital(y);
            for(int j=0;j<4*m;j++){
                r[j]=r[j]+y[j]*(1./keep);
                s[j]=s[j]+adj[j]*(1./keep);
            }
        }
        return {r,s};
    }
};

int main(){
    constexpr int s=4,b=2, burn=96, keep=128;
    constexpr double beta=2.299188;
    cout<<fixed<<setprecision(7);
    Lattice real(s,b,beta,false,20270101,true);
    for(int k=0;k<192;k++)real.sweep();
    auto y=real.signal();
    double d=0;
    for(auto v:y)d+=2-v.sq()/2;
    cout<<"CPU SU(2) 4^3 x 8, beta="<<beta<<", one record. Cut mean deficit "<<d/y.size()<<"\n";
    RNG noise(9091);
    int seed=3001;
    for(double u:{0., beta/4,beta/2,beta}){
        Record z;
        for(auto v:y)z.push_back(v*u+noise.noise()*sqrt(u));
        array<array<Record,2>,4> runs;
        for(int j=0;j<4;j++){
            Lattice a(s,b,beta,j%2,seed++,j<2);
            a.condition(z,u);
            a.check(z,u);
            runs[j]=a.average(burn,keep);
            a.check(z,u);
        }
        for(int mode=0;mode<2;mode++){
            array<Record,4> m;
            for(int i=0;i<4;i++)m[i]=runs[i][mode];
            double raw=0,cross=0,disagreement=0;
            for(size_t j=0;j<y.size();j++){
                Q a=m[0][j]-m[1][j], c=m[2][j]-m[3][j];
                raw+=(a.sq()+c.sq())/4;
                cross+=a.dot(c)/2;
                disagreement+=(a-c).sq()/4;
            }
            assert(abs(raw-cross-disagreement)<1.e-8);
            if(mode==1 && u==0)assert(raw==0 && cross==0);
            cout<<(mode?"orbit ":"plain ")<<"u="<<u<<" raw="<<raw<<" cross="<<cross
                <<" raw-cross="<<disagreement<<"\n";
        }
    }
    cout<<"Posterior action and local staple checks PASS. Single-history diagnostics only.\n";
}
