// Exact planar-link gradient and partial Haar Laplacian of a normalized, extended Wilson loop.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#define YM_BAND_CURRENT_LIBRARY
namespace existing {
#include "mixed_band_current.cpp"
}

using existing::Q;
using existing::Random;
using existing::dot;
using existing::identity;
using existing::inverse;
using existing::mul;
using existing::slice::Fields;
using existing::band::Vec;
namespace smooth {
constexpr int L=6,N=6,V=216,sites=N*V;
constexpr std::array<double,5> weight={.05,.175,.55,.175,.05};
using Directions=std::array<Vec,4>;
using Row=std::array<double,31>; // 3*(A,F0,Fside,F0²,F0Fside,Fside²,Q1,Q2,h²), m1,G1,m2,G2
using Read=std::array<double,6>; // h, D along four fields, negative partial Laplacian
struct Tap {int edge,len;std::array<int,2> left{},right{};};
struct Link { Q q{},lap{};std::array<Q,4> d{}; };
struct Square {std::array<int,8> edge;};
using Settings=std::array<Tap,5>;
int mod(int i,int n) {return existing::slice::mod(i,n);}
int spatial(int pos,int mu,int d) {
    int s=mu==1?1:mu==2?L:L*L;
    return pos+(mod(pos/s%L+d,L)-pos/s%L)*s;
}
int code(int site,int mu){return 2*(4*site+mu);}
int qcode(int x,int y){return mod(x,3)+3*mod(y,3);}
void add(Q& q,const Q& p,double w){for(int c=0;c<4;++c)q[c]+=w*p[c];}

class Geometry {
    int seam;
    existing::band::Observer legacy;
    std::array<std::array<int,2>,3> plane={{{1,2},{1,3},{2,3}}};
    std::array<int,3> normal={3,2,1};
    std::vector<Settings> taps;
    std::vector<Square> loops;
    std::array<int,sites> previous{},following{};
    std::array<std::array<int,9>,V> shifted{};
    std::vector<existing::slice::Corner> corners;
    std::array<std::array<double,4>,V> waves{};

    static int index(int site,int p,int j){return 6*site+2*p+j;}
    static Q path(const Fields& f,const std::array<int,2>& edges,int len) {
        return !len?identity:len==1?f[edges[0]]:mul(f[edges[0]],f[edges[1]]);
    }
    static Q carry(const Q& a,const Q& b,const Q& q,int length) {
        return length?mul(mul(a,q),b):q;
    }
    static Q tang(const Vec& d,const Q& q){return mul({0,d[0],d[1],d[2]},q);}
    Link readlink(const Fields& f,const Settings& table,const std::vector<Directions>* fields) const {
        Link e;
        std::array<Q,5> grains;
        for(int k=0;k<5;++k) {
            const auto& a=table[k];const auto& u=f[a.edge];
            Q left=path(f,a.left,a.len),right=inverse(path(f,a.right,a.len));
            grains[k]=carry(left,right,u,a.len);
            add(e.q,grains[k],weight[k]);
            if(fields)for(int j=0;j<4;++j)
                add(e.d[j],carry(left,right,tang((*fields)[a.edge/2][j],u),a.len),weight[k]);
        }
        double radius=std::sqrt(dot(e.q,e.q));
        if(radius<.09999999)throw std::logic_error("normal smoothing failed its lower bound");
        for(double& a:e.q)a/=radius;
        if(!fields)return e;
        for(auto& v:e.d){double a=dot(v,e.q);for(int j=0;j<4;++j)v[j]=(v[j]-a*e.q[j])/radius;}
        for(int k=0;k<5;++k) {
            double a=dot(e.q,grains[k]),v=weight[k]/radius;
            add(e.lap,e.q,v*v*(2+3*a*a)-3*v*a);
            add(e.lap,grains[k],3*v-2*a*v*v);
        }
        return e;
    }
    static Read values(const std::vector<Link>& edges,const Square& loop) {
        std::array<Q,9> before;before[0]=identity;
        for(int j=0;j<8;++j) {
            int e=loop.edge[j];const auto& u=edges[e/2].q;
            before[j+1]=mul(before[j],e%2?inverse(u):u);
        }
        Read r{};r[0]=before[8][0];Q after=identity;
        for(int j=8;j-->0;) {
            int e=loop.edge[j];const auto& v=edges[e/2];
            Q tail=mul(after,before[j]),grad=e%2?tail:inverse(tail);
            for(int h=0;h<4;++h)r[h+1]+=dot(grad,v.d[h]);
            r[5]+=dot(grad,v.lap);
            after=mul(e%2?inverse(v.q):v.q,after);
        }
        return r;
    }
    double individual(const Fields& f,const Square& loop) const {
        Q q=identity;
        for(auto e:loop.edge){Q u=readlink(f,taps[e/2],nullptr).q;q=mul(q,e%2?inverse(u):u);}
        return q[0];
    }
    static Q rotate(const Q& q,const Vec& d,double h) {
        double len=std::sqrt(existing::band::inner(d,d));
        if(len==0)return q;
        double sc=std::sin(h*len)/len;
        return mul({std::cos(h*len),sc*d[0],sc*d[1],sc*d[2]},q);
    }
public:
    explicit Geometry(int kind):seam(kind),legacy(L,N,2,kind),taps(6*sites),loops(3*sites) {
        for(int a=0;a<sites;++a) {
            int t=a/V,r=a%V;
            following[a]=t+1<N?a+V:spatial(spatial(r,1,2*(kind>=1)),2,2*(kind==2));
            previous[following[a]]=a;
            for(int p=0;p<3;++p) {
                for(int j=0;j<2;++j)for(int k=-2;k<=2;++k) {
                    int mu=plane[p][j],perp=normal[p],sgn=k<0?-1:1;
                    int x=a,y=spatial(a,mu,1);auto& tap=taps[index(a,p,j)][k+2];tap.len=std::abs(k);
                    for(int d=0;d<tap.len;++d) {
                        int xx=spatial(x,perp,sgn),yy=spatial(y,perp,sgn);
                        tap.left[d]=k<0?code(xx,perp)^1:code(x,perp);
                        tap.right[d]=k<0?code(yy,perp)^1:code(y,perp);
                        x=xx;y=yy;
                    }
                    tap.edge=code(x,mu);
                }
                auto& loop=loops[3*a+p];int x=a,ix=0;
                for(int leg=0;leg<4;++leg)for(int d=0;d<2;++d) {
                    int j=leg%2,sgn=leg<2?1:-1;
                    int next=spatial(x,plane[p][j],sgn);
                    loop.edge[ix++]=2*index(sgn>0?x:next,p,j)+(sgn<0);x=next;
                }
                if(x!=a)throw std::logic_error("open smooth square");
            }
        }
        for(int r=0;r<V;++r) {
            for(int x=0;x<3;++x)for(int y=0;y<3;++y)
                shifted[r][qcode(x,y)]=spatial(spatial(r,1,2*x),2,2*y);
            double x=2*std::acos(-1.)*(r%L)/L,y=2*std::acos(-1.)*(r/L%L)/L;
            waves[r]={std::cos(x+y),std::sin(x+y),std::cos(x-y),std::sin(x-y)};
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)for(int sw=0;sw<2;++sw)
        for(int sx:{-1,1})for(int sy:{-1,1}) {
            auto turn=[=](int x,int y){return sw?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y};};
            auto diff=turn(e%2-d%2,e/2-d/2);
            if(diff[0]!=(kind>=1)||diff[1]!=(kind==2))continue;
            existing::slice::Corner c{d==0||d==3?1:-1,e==0||e==3?1:-1,{},{}};
            for(int k=0;k<4;++k){auto v=turn(k%2-d%2,k/2-d/2);c.x[k]=v[0];c.y[k]=v[1];}
            corners.push_back(c);
        }
    }
    std::vector<Directions> directions(const Fields& f) const {
        auto fs=legacy.force(f);std::vector<Directions> d(4*sites);
        for(int a=0;a<sites;++a)for(int mu=1;mu<=3;++mu) {
            int e=4*a+mu,b=previous[a],c=following[a];
            d[e][0]=fs[e].before;existing::band::add(d[e][0],fs[e].after,-1);
            d[e][1]=existing::band::total(fs[e]);
            d[e][2]=existing::band::ad(inverse(f[8*b]),existing::band::total(fs[4*b+mu]));
            d[e][3]=existing::band::ad(f[8*a],existing::band::total(fs[4*c+mu]));
        }
        return d;
    }
    Row measure(const Fields& f,const Fields& ape,double beta) const {
        const auto d=directions(f);
        std::array<std::vector<Link>,2> edges={std::vector<Link>(taps.size()),std::vector<Link>(taps.size())};
        for(size_t i=0;i<taps.size();++i) {
            int e=taps[i][2].edge;auto& raw=edges[0][i];raw.q=f[e];add(raw.lap,raw.q,3);
            for(int k=0;k<4;++k)raw.d[k]=tang(d[e/2][k],f[e]);
            edges[1][i]=readlink(f,taps[i],&d);
        }
        std::vector<double> ref(3*sites),low(3*sites);
        std::array<std::array<std::array<double,4>,3>,N> coeff{};
        for(int a=0;a<sites;++a)for(int p=0;p<3;++p) {
            Q q=identity;int i=3*a+p;
            for(int e:loops[i].edge){int base=taps[e/2][2].edge;q=mul(q,ape[base^(e%2)]);}
            ref[i]=q[0];for(int v=0;v<4;++v)coeff[a/V][p][v]+=q[0]*waves[a%V][v]*(2./V);
        }
        for(int a=0;a<sites;++a)for(int p=0;p<3;++p)
            for(int v=0;v<4;++v)low[3*a+p]+=coeff[a/V][p][v]*waves[a%V][v];
        Row out{};
        for(int t=0;t<N;++t) {
            int mid=(t+3)%N,wrap=(t+3)/N;
            std::array<std::array<Read,9>,3> cor{};
            std::array<std::array<std::array<double,9>,2>,2> ends{};
            for(int r=0;r<V;++r)for(int p=0;p<3;++p) {
                int ii=3*(mid*V+r)+p;
                std::array<Read,2> obs={values(edges[0],loops[ii]),values(edges[1],loops[ii])};
                for(int q=0;q<9;++q) {
                    int rr=3*(t*V+shifted[r][q])+p;
                    double a=ref[rr]/(3*V),l=low[rr]/(3*V);
                    for(int j=0;j<6;++j){
                        cor[0][q][j]+=a*obs[0][j];cor[1][q][j]+=a*obs[1][j];cor[2][q][j]+=l*obs[1][j];
                    }
                    for(int k=1;k<=2;++k)for(int arm=0;arm<2;++arm) {
                        int time=mod(t+3+(arm?1:-1)*k,N);
                        ends[k-1][arm][q]+=a*ref[3*(time*V+r)+p];
                    }
                }
            }
            for(const auto& c:corners) {
                auto signed_sum=[&](auto get,int crossings) {
                    double val=0;
                    for(int k=0;k<4;++k){int q=qcode(c.x[k]-crossings*(seam>=1),c.y[k]-crossings*(seam==2));
                        val+=(k==0||k==3?1.:-1.)*get(q);}
                    return val;
                };
                double mark=c.first-c.second,diff[2]{};
                for(int k=1;k<=2;++k){
                    for(int arm=0;arm<2;++arm)diff[k-1]+=(arm?-1.:1.)*signed_sum(
                        [&](int q){return ends[k-1][arm][q];},(t+3+(arm?1:-1)*k)/N);
                    out[27+2*(k-1)]+=mark*diff[k-1];out[28+2*(k-1)]+=diff[k-1]*diff[k-1];
                }
                for(int typ=0;typ<3;++typ) {
                    Read z{};for(int v=0;v<6;++v)z[v]=signed_sum([&](int q){return cor[typ][q][v];},wrap);
                    double odd=.5*beta*z[1],f0=z[5]-beta*z[2],side=-beta*(z[3]+z[4]);int ix=9*typ;
                    std::array<double,9> entry={mark*odd,f0,side,f0*f0,f0*side,side*side,
                                                 diff[0]*odd,diff[1]*odd,z[0]*z[0]};
                    for(int j=0;j<9;++j)out[ix+j]+=entry[j];
                }
            }
        }
        for(double& v:out)v/=N*corners.size();
        return out;
    }
    void check(const existing::slice::Box& box,Random& rng) const {
        auto f=box.initial(rng,true);
        auto require=[](double a,double b,double tol){if(std::abs(a-b)>tol)throw std::runtime_error("smooth differential/geometry check");};
        for(int i=0;i<4;++i)for(int j=0;j<4;++j){
            double gram=0.,mean=0.;
            for(const auto& v:waves){gram+=v[i]*v[j]*(2./V);mean+=v[i]/V;}
            require(gram,i==j?1.:0.,1e-13);require(mean,0.,1e-13);
        }
        for(int pl=0;pl<3;++pl){
            int p=normal[pl],stride=p==1?1:p==2?L:L*L,mu=plane[pl][0];
            Fields weak(8*sites,identity);double k=2*std::acos(-1.)/L;
            for(int a=0;a<sites;++a){double ang=1e-5*std::cos(k*(a/stride%L));
                existing::slice::put(weak,code(a,mu),{std::cos(ang),0.,0.,std::sin(ang)});}
            double gain=.55+.35*std::cos(k)+.10*std::cos(2*k);
            require(readlink(weak,taps[index(0,pl,0)],nullptr).q[3]/1e-5,gain,1e-10);
        }
        const auto d=directions(f);std::vector<Link> sm(taps.size());
        for(size_t i=0;i<taps.size();++i)sm[i]=readlink(f,taps[i],&d);
        for(int pl=0;pl<3;++pl){
            auto loop=loops[3*(3*V+17)+pl];auto expected=values(sm,loop);
            std::vector<int> active;
            for(int e:loop.edge)for(auto b:taps[e/2])active.push_back(b.edge);
            auto sorted=active;std::sort(sorted.begin(),sorted.end());
            if(std::adjacent_find(sorted.begin(),sorted.end())!=sorted.end())throw std::logic_error("shared active edge");
            double h=.0005,lap=0;
            auto moved=[&](int edge,const Vec& v,double step){Fields g=f;
                existing::slice::put(g,edge,rotate(f[edge],v,step));return individual(g,loop);};
            for(int e:active)for(int axis=0;axis<3;++axis){Vec v{};v[axis]=1;
                lap+=(-moved(e,v,2*h)+16*moved(e,v,h)-30*expected[0]+16*moved(e,v,-h)-moved(e,v,-2*h))/(12*h*h);}
            require(-lap,expected[5],2e-6);
            for(int j=0;j<4;++j) {
                auto collective=[&](double step){Fields g=f;for(int e:active)
                    existing::slice::put(g,e,rotate(f[e],d[e/2][j],step));return individual(g,loop);};
                require((collective(-2*h)-8*collective(-h)+8*collective(h)-collective(2*h))/(12*h),expected[j+1],2e-7);
            }
        }
        existing::smeared::SpatialAPE ape(L,N);
        auto smooth=ape.apply(f,4);auto r=measure(f,smooth,2.510363);
        auto old=legacy.measure(f,smooth,2.510363);
        for(int j=0;j<6;++j)require(r[j],old[j],1e-10);
        for(int j=0;j<2;++j){require(r[6+j],old[8+6*j],1e-10);require(r[27+2*j],old[6+6*j],1e-10);
            require(r[28+2*j],old[7+6*j],1e-10);}
        Fields rotated=f;
        for(int a=0;a<sites;++a)for(int mu=0;mu<4;++mu)
            existing::slice::put(rotated,code(a,mu),f[code(following[a],mu)]);
        auto translated=measure(rotated,ape.apply(rotated,4),2.510363);
        for(size_t i=0;i<r.size();++i)require(translated[i],r[i],1e-10);
        std::vector<Q> g(sites);for(auto& q:g)q=rng.haar();
        for(int a=0;a<sites;++a)for(int mu=0;mu<4;++mu) {
            int b=mu?spatial(a,mu,1):following[a];int e=code(a,mu);
            existing::slice::put(f,e,mul(g[a],mul(f[e],inverse(g[b]))));
        }
        auto after=measure(f,ape.apply(f,4),2.510363);
        for(size_t i=0;i<r.size();++i)require(after[i],r[i],1e-10);
        if(seam!=1)for(int j=0;j<3;++j)require(r[9*j],0.,1e-13);
    }
};
}

int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="--check"){
        Random rng(62924039493);
        for(int c=0;c<3;++c)smooth::Geometry(c).check(existing::slice::Box(6,6,2,c),rng);
        std::cout<<"Three Wilson geometries: forces, Haar Laplacian, Fourier and weak wave, bare baseline, shifted time origin, gauge passed.\n";
        return 0;
    }
    if(argc!=7)throw std::invalid_argument("seam warm sweeps stride block seed");
    int c=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),block=std::stoi(argv[5]);auto seed=std::stoull(argv[6]);
    if(warm<0||count<=0||stride<=0||block<=0||count%(stride*block))throw std::invalid_argument("incomplete block");
    existing::slice::Box box(6,6,2,c);smooth::Geometry obs(c);existing::smeared::SpatialAPE ape(6,6);
    Random rng(seed);auto f=box.initial(rng,seed%2);smooth::Row sum{};
    std::cout<<std::setprecision(14)<<"# L 6 N 6 beta 2.510363 seam "<<c<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<"\n";
    for(int i=1;i<=warm+count;++i){box.sweep(f,2.510363,rng);int t=i-warm;
        if(t<=0||t%stride)continue;
        auto values=obs.measure(f,ape.apply(f,4),2.510363);
        for(size_t j=0;j<sum.size();++j)sum[j]+=values[j];
        if(t%(stride*block))continue;
        std::cout<<t;for(double& v:sum){std::cout<<' '<<v/block;v=0;}std::cout<<'\n';
    }
}
