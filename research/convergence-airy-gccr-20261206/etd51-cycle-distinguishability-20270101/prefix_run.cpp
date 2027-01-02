// ETD51. Standalone adaptation of ETD50 wilson.cpp, with independently
// varying plaquette couplings and a single-key prefix test.
// Diagnostic only. No guarantee of thermalization or continuum control.
#include <numeric>
#include <stdexcept>
#include <cassert>
#ifdef NDEBUG
#error "Tests require assertions."
#endif
#include <algorithm>
#include <array>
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
         up(N),dn(N),links(4*N),src(4*N),timebeta(3*N,beta) {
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
        return max(mu,nu)==3?timebeta[3*v+min(mu,nu)]:beta;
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

    void condition(const Record& z, const vector<double>& t){
        assert(int(z.size())==4*m && z.size()==t.size());
        int j=0;
        for(int v:cuts)for(int i=0;i<3;i++,j++){
            assert(t[j]>=0 && t[j]<=beta+1.e-12);
            src[4*v+i]=src[4*up[v][3]+i]=z[j];
            timebeta[3*v+i]=beta-t[j];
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
    void check(const Record& z, const vector<double>& t, int target){
        auto y=signal();
        double rhs=logweight(true);
        for(size_t j=0;j<y.size();j++)rhs+=z[j].dot(y[j])+t[j]*(1-y[j].sq()/2);
        double base=logweight(false);
        assert(abs(base-rhs)<1.e-8);
        int start=cuts[target/3], stop=up[start][target%3];
        Q rot=Q{1,2,3,4}.unit();
        for(int point:{start,stop}){
            int j=0;
            double diff=0;
            for(int v:cuts)for(int i=0;i<3;i++,j++){
                if(point==v)diff+=z[j].dot(rot*y[j]-y[j]);
                if(point==up[v][i])diff+=z[j].dot(y[j]*rot.bar()-y[j]);
            }
            Q H=orbit(point);
            assert(abs(diff-(rot.dot(H)-H.a))<1.e-9);
        }
        int e=4*cuts[target/3]+target%3;
        for(int i=0;i<10;i++){
            int k=(e+53*i)%(4*N);
            if(frozen(k/4,k%4))continue;
            Q old=links[k], trial=Q{2,3,4,1}.unit(), h=field(k/4,k%4);
            links[k]=trial;
            assert(abs(logweight(false)-base-(trial-old).dot(h))<1.e-8);
            links[k]=old;
        }
    }
    Q edge(int v,int i)const{
        return L(v,i)+L(up[v][3],i);
    }
    // Linear field for the orbit of a single vertex rotating the two
    // adjacent layers together at a cut. Do not rotate the readout z.
    Q orbit(int v)const{
        Q h;
        for(int i=0;i<3;i++){
            int w=dn[v][i];
            h=h+src[4*v+i]*edge(v,i).bar()+src[4*w+i].bar()*edge(w,i);
        }
        return h;
    }
};

constexpr int side=4, K=3, M=12*side*side*side, Nread=K*M, points=48;
#ifdef EXTENDED_RUN
constexpr int reps=12, burn=192, keep=192, outer=320;
constexpr unsigned long long seed_base=8000000ULL;
#else
constexpr int reps=6, burn=96, keep=96, outer=160;
constexpr unsigned long long seed_base=0ULL;
#endif
constexpr double coupling=2.299188, delta=coupling/K, var=1.5;
using Row = array<double,points>;
using Cells = array<Row,8>;
using Vec = array<double,7>;

// E_{g Haar} exp(g.H) = 2 I1(|H|)/|H|. Series in |H|^2.
double F(double x){
    double term=1, s=1;
    for(int j=1;j<=400;j++){
        term*=x/(4.*j*(j+1));
        s+=term;
        if(term<1.e-16*s){
            assert(isfinite(s));
            return s;
        }
    }
    throw runtime_error("Bessel series too long");
}
struct Output {
    array<Q,points> z;
    Row mult;
    explicit Output(RNG& rng){
        for(int j=0;j<points;j++){
            z[j]=j%2?z[j-1]*(-1):rng.noise()*sqrt(var);
            mult[j]=var*var*exp(-.5*(1-1/var)*z[j].sq());
        }
    }
};
void add_density(const Lattice& a, int key, const Output& out, Row& p, Row& orb){
    int v=a.cuts[key/3],i=key%3,w=a.up[v][i];
    Q c=a.edge(v,i)*sqrt(delta), H=a.orbit(v), J=a.orbit(w);
    double f=F(H.sq()),g=F(J.sq()),k=exp(-.5*c.sq())/keep;
    for(int j=0;j<points;j++){
        Q z=out.z[j];
        double base=k*out.mult[j];
        p[j]+=base*exp(z.dot(c));
        orb[j]+=base*.5*(F((H+z*c.bar()).sq())/f+F((J+z.bar()*c).sq())/g);
    }
}
Vec scores(const Cells& tab){
    Vec total{};
    for(int j=0;j<points;j++){
        double p[4],q[4],s[4],d[4];
        for(int k=0;k<4;k++){
            p[k]=tab[2*k][j]; q[k]=tab[2*k+1][j];
            s[k]=(p[k]+q[k])/2;
            d[k]=(p[k]-q[k])/2;
            assert(s[k]>0 && isfinite(s[k]));
        }
        double mean_s=(s[0]+s[1]+s[2]+s[3])/4;
        total[5]+=((p[0]-p[1])*(p[2]-p[3])+(q[0]-q[1])*(q[2]-q[3]))/(8*mean_s);
        total[6]+=mean_s;
        // Each contrast uses one hot and one cold batch, with both
        // denominator batches disjoint. Never clip the product to zero.
        for(int i:{0,1})for(int k:{2,3}){
            double a=s[1-i], b=s[5-k];
            double U=.5*(1/a+1/b), L=U*(1-(a-b)*(a-b)/(a*b));
            double cross=d[i]*d[k], raw=.5*(d[i]*d[i]+d[k]*d[k]);
            total[0]+=raw*U/4;
            total[1]+=cross*U/4;
            total[2]+=cross*L/4;
            total[3]+=(d[i]-d[k])*(d[i]-d[k])*U/8;
            total[4]+=cross/(.5*(a+b))/4;
        }
    }
    for(double& x:total){x/=points;assert(isfinite(x));}
    assert(abs(total[0]-total[1]-total[3])<1.e-9);
    return total;
}
struct Result {array<Vec,2> x;};
Result run(int b,int round,int index){
    const unsigned long long seed=seed_base+300000ULL*b+10000*round+100*index;
    RNG r(seed+1);
    Lattice real(side,b,coupling,false,seed+2,true);
    for(int k=0;k<outer;k++)real.sweep();
    auto y=real.signal();
    vector<int> order(M);
    iota(order.begin(),order.end(),0);
    RNG fixed(20270101);
    shuffle(order.begin(),order.end(),fixed.engine);
    int pos=uniform_int_distribution<int>(0,M-1)(r.engine), key=order[pos];
    Record h(M);
    vector<double> t(M);
    for(int j=0;j<round*M+pos;j++){
        int e=order[j%M];
        t[e]+=delta;
        h[e]=h[e]+y[e]*delta+r.noise()*sqrt(delta);
    }
    assert(abs(t[key]-round*delta)<1.e-12);
    Output out(r);
    Cells plain{},orb{};
    for(int k=0;k<8;k++){
        Lattice a(side,b,coupling,k%2,seed+10+k,k<4);
        a.condition(h,t);
        a.check(h,t,key);
        for(int it=0;it<burn+keep;it++){
            a.sweep();
            if(it>=burn)add_density(a,key,out,plain[k],orb[k]);
        }
        a.check(h,t,key);
    }
    return {{scores(plain),scores(orb)}};
}
void tests(){
    for(int i=1;i<120;i++){
        double x=i/2.;
        assert(abs(F(x*x)/(2*cyl_bessel_i(1,x)/x)-1)<1.e-12);
    }
    Cells equal{};
    for(int k=0;k<4;k++)for(int j=0;j<points;j++)
        equal[2*k][j]=equal[2*k+1][j]=1.+k+.2*j;
    auto zero=scores(equal);
    for(int i=0;i<5;i++)assert(zero[i]==0);
    // Exhaust all sign combinations of independent unbiased batches
    // around p=1.25 and q=.75. Exact target d^2/s = 1/16.
    Vec bracket{};
    for(unsigned mask=0;mask<256;mask++){
        for(int k=0;k<8;k++)equal[k].fill((k%2?.75:1.25)+((mask>>k)&1?.2:-.2));
        auto x=scores(equal);
        for(size_t j=0;j<x.size();j++)bracket[j]+=x[j]/256;
    }
    assert(bracket[2]<.0625 && .0625<bracket[4] && bracket[4]<bracket[1]);
    assert(bracket[0]>bracket[1] && abs(bracket[5])<1.e-12);
    // Accounts for all batches and hot/cold pairings. In the two untouched
    // batches s has law (4,5,6)/5 with probabilities (1,2,1)/4.
    assert(abs(bracket[2]-563./9216)<1.e-12);
    assert(abs(bracket[4]-6401./101376)<1.e-12);
    assert(abs(bracket[1]-49./768)<1.e-12);
    assert(abs(bracket[0]-539./6400)<1.e-12);
    // Integrated checks against the ideal Gaussian reference: two equal
    // target centers (+x,-x respectively) differ only in their first axis.
    double val=0;
    for(int i=-12000;i<=12000;i++){
        double x=i/1000.,p=exp(-.5*(x-1)*(x-1)),q=exp(-.5*(x+1)*(x+1));
        for(int k=0;k<4;k++){
            equal[2*k].fill(p);equal[2*k+1].fill(q);
        }
        auto v=scores(equal);
        assert(abs(v[0]-v[2])<1.e-12 && abs(v[2]-.5*(p-q)*(p-q)/(p+q))<1.e-12);
        assert(v[5]==0);
        val+=v[1]/(1000*sqrt(2*acos(-1.)));
    }
    assert(abs(val-.5504005)<1.e-7);
    cout<<"target +/-1, exact densities, integrated triangular score "<<val<<"\n";
}
int main(){
    cout<<fixed<<setprecision(7);
    tests();
    constexpr int jobs=2*K*reps;
    array<Result,jobs> results{};
    #pragma omp parallel for num_threads(4) schedule(static,1)
    for(int job=0;job<jobs;job++)
        results[job]=run(2+job/(K*reps),(job/reps)%K,job%reps);
    cout<<"s="<<side<<" beta="<<coupling<<" N="<<Nread<<" burn/keep="<<burn<<"/"<<keep
        <<" histories/round="<<reps<<" Gaussian points="<<points<<"\n";
    cout<<"b,round(0=all),orbit,Nraw,Ncross,Nlower,Nraw-cross,Npooled,Nnull,mean-density,SE(Ncross),SE(Nnull)\n";
    for(int b:{2,3})for(int r=0;r<=K;r++)for(int mode:{0,1}){
        Vec mean{},se2{};
        int nr=r?1:K;
        for(int t=0;t<K;t++){
            if(r && t!=r-1)continue;
            Vec mt{},sq{};
            for(int rep=0;rep<reps;rep++){
                Vec a=results[((b-2)*K+t)*reps+rep].x[mode];
                for(size_t j=0;j<a.size();j++){
                    double v=j<6?Nread*a[j]:a[j];
                    mt[j]+=v/reps;
                    sq[j]+=v*v/reps;
                }
            }
            for(size_t j=0;j<mt.size();j++){
                mean[j]+=mt[j]/nr;
                se2[j]+=max(0.,sq[j]-mt[j]*mt[j])/((reps-1)*nr*nr);
            }
        }
        cout<<b<<","<<r<<","<<mode;
        for(double v:mean)cout<<","<<v;
        cout<<","<<sqrt(se2[1])<<","<<sqrt(se2[5])<<"\n";
    }
}
