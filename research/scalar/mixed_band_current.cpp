// Haar integration by parts on complete time bands in the positive Wilson torus.
#define YM_MIXED_APE_LIBRARY
#include "mixed_slice_smearing.cpp"

namespace band {
using slice::Fields;
using Vec = std::array<double,3>;
using Stats = std::array<double,18>;  // common A, F0, Fside, F0^2, F0 Fside, Fside^2, then 6 per width
using Sums = std::array<double,7>;     // h, signed temporal force, total force, two neighbors, two endpoint probes
struct Face {
    std::array<int,8> edge{};
    int size=0;
};
struct Forces { Vec before{},after{},magnetic{}; };

void add(Vec& a,const Vec& b,double w=1.) { for(int j=0;j<3;++j)a[j]+=w*b[j]; }
double inner(const Vec& a,const Vec& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Vec ad(const Q& h,const Vec& v) {
    const Q q=mul(h,mul({0.,v[0],v[1],v[2]},inverse(h)));
    return {q[1],q[2],q[3]};
}
Vec total(const Forces& f) { Vec out=f.magnetic; add(out,f.before);add(out,f.after);return out; }

template<class Func>
double evaluate(const Face& loop,const Fields& field,Func visitor) {
    std::array<Q,9> prefix,suffix;
    prefix[0]=suffix[loop.size]=identity;
    for(int i=0;i<loop.size;++i)prefix[i+1]=mul(prefix[i],field[loop.edge[i]]);
    for(int i=loop.size;i-->0;)suffix[i]=mul(field[loop.edge[i]],suffix[i+1]);
    for(int i=0;i<loop.size;++i) {
        bool backwards=loop.edge[i]%2;
        Q start=backwards?mul(suffix[i+1],prefix[i+1]):mul(suffix[i],prefix[i]);
        double sign=backwards?1.:-1.;
        visitor(loop.edge[i]/2,Vec{sign*start[1],sign*start[2],sign*start[3]},i);
    }
    return prefix[loop.size][0];
}

class Observer {
    int L,N,V,s,seam;
    std::vector<std::array<int,4>> next;
    std::vector<int> prev;
    std::vector<std::array<int,9>> shift;
    std::vector<Face> action_faces,loops;
    std::vector<slice::Corner> corners;
    static int mod(int t,int n){return slice::mod(t,n);}
    static int qi(int x,int y){return slice::mod(x,3)+3*slice::mod(y,3);}
    int rshift(int r,int dx,int dy) const {
        return mod(r%L+dx,L)+L*mod(r/L%L+dy,L)+L*L*(r/(L*L));
    }
    Face square(int at,int i,int j,int side) const {
        Face f;int a=at,b=at;std::array<int,4> rev{};
        auto walk=[&](int& x,int mu){int e=2*(4*x+mu);x=next[x][mu];return e;};
        for(int k=0;k<side;++k)f.edge[f.size++]=walk(a,i);
        for(int k=0;k<side;++k)f.edge[f.size++]=walk(a,j);
        for(int k=0;k<side;++k)rev[k]=walk(b,j);
        for(int k=0;k<side;++k)rev[k+side]=walk(b,i);
        for(int k=2*side;k-->0;)f.edge[f.size++]=slice::rev(rev[k]);
        if(a!=b)throw std::runtime_error("open band face");
        return f;
    }
    static double trace(const Face& p,const Fields& f) {
        Q q=identity;
        for(int i=0;i<p.size;++i)q=mul(q,f[p.edge[i]]);
        return q[0];
    }
public:
    Observer(int l,int n,int displacement,int kind):L(l),N(n),V(l*l*l),s(displacement),seam(kind),
        next(N*V),prev(N*V),shift(V) {
        if(L!=6||N!=6||s!=2||seam<0||seam>2)throw std::invalid_argument("registered 6^4 geometry");
        for(int a=0;a<N*V;++a) {
            int r=a%V,t=a/V;
            next[a][0]=t+1<N?a+V:rshift(r,s*(kind>=1),s*(kind==2));
            next[a][1]=t*V+rshift(r,1,0);next[a][2]=t*V+rshift(r,0,1);
            next[a][3]=t*V+r% (L*L)+L*L*mod(r/(L*L)+1,L);
            prev[next[a][0]]=a;
        }
        for(int r=0;r<V;++r)for(int x=-1;x<=1;++x)for(int y=-1;y<=1;++y)
            shift[r][qi(x,y)]=rshift(r,s*x,s*y);
        for(int a=0;a<N*V;++a)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j) {
            action_faces.push_back(square(a,i,j,1));
            if(i)loops.push_back(square(a,i,j,2));
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)for(int swap=0;swap<2;++swap)
        for(int sx:{-1,1})for(int sy:{-1,1}) {
            auto rotate=[=](int x,int y){return swap?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y};};
            auto w=rotate(e%2-d%2,e/2-d/2);
            if(w[0]!=(kind>=1)||w[1]!=(kind==2))continue;
            slice::Corner c{d==0||d==3?1:-1,e==0||e==3?1:-1,{},{}};
            for(int i=0;i<4;++i){auto pos=rotate(i%2-d%2,i/2-d/2);c.x[i]=pos[0];c.y[i]=pos[1];}
            corners.push_back(c);
        }
    }
    std::vector<Forces> force(const Fields& field) const {
        std::vector<Forces> fs(4*N*V);
        for(const Face& face:action_faces) {
            const bool electric=(face.edge[0]/2)%4==0;
            evaluate(face,field,[&](int edge,const Vec& value,int pos) {
                if(edge%4==0)return;
                auto& f=fs[edge];
                add(!electric?f.magnetic:pos==1?f.before:f.after,value);
            });
        }
        return fs;
    }
    double spatial_difference(const std::vector<double>& values,int time,int r,int q,int plane) const {
        return values[3*(time*V+shift[r][q])+plane];
    }
    Stats measure(const Fields& field,const Fields& smooth,double beta) const {
        const auto fs=force(field);
        std::vector<double> ref(loops.size());
        for(size_t i=0;i<loops.size();++i)ref[i]=trace(loops[i],smooth);
        using V4=std::array<Vec,4>;
        std::vector<V4> directions(4*N*V);
        for(int a=0;a<N*V;++a)for(int mu=1;mu<=3;++mu) {
            int e=4*a+mu,p=prev[a],n=next[a][0];
            auto& v=directions[e];
            v[0]=fs[e].before;add(v[0],fs[e].after,-1.);
            v[1]=total(fs[e]);
            v[2]=ad(inverse(field[8*p]),total(fs[4*p+mu]));
            v[3]=ad(field[8*a],total(fs[4*n+mu]));
        }
        Stats out{};
        for(int origin=0;origin<N;++origin) {
            int mid=mod(origin+N/2,N),wrap=(origin+N/2)/N;
            std::array<Sums,9> corr{};
            std::array<std::array<std::array<double,9>,2>,2> endpoints{};
            for(int r=0;r<V;++r)for(int pl=0;pl<3;++pl) {
                std::array<double,4> dotted{};
                double tr=evaluate(loops[3*(mid*V+r)+pl],field,[&](int e,const Vec& d,int) {
                    for(int j=0;j<4;++j)dotted[j]+=inner(d,directions[e][j]);
                });
                for(int q=0;q<9;++q) {
                    double reference=spatial_difference(ref,origin,r,q,pl)/(3.*V);
                    corr[q][0]+=reference*tr;
                    for(int j=0;j<4;++j)corr[q][j+1]+=reference*dotted[j];
                    for(int k=1;k<=2;++k)for(int arm=0;arm<=1;++arm) {
                        int time=mod(origin+N/2+(arm?1:-1)*k,N);
                        endpoints[k-1][arm][q]+=reference*ref[3*(time*V+r)+pl];
                    }
                }
            }
            for(const auto& corner:corners) {
                auto read=[&](const auto& table,int crossings){
                    double value=0;
                    for(int i=0;i<4;++i) {
                        int q=qi(corner.x[i]-crossings*(seam>=1),corner.y[i]-crossings*(seam==2));
                        value+=(i==0||i==3?1.:-1.)*table(q);
                    }
                    return value;
                };
                std::array<double,5> obs{};
                for(int j=0;j<5;++j)obs[j]=read([&](int q){return corr[q][j];},wrap);
                double mark=corner.first-corner.second,score=.5*beta*mark*obs[1];
                double f0=24.*obs[0]-beta*obs[2],side=-beta*(obs[3]+obs[4]);
                out[0]+=score;out[1]+=f0;out[2]+=side;out[3]+=f0*f0;out[4]+=f0*side;out[5]+=side*side;
                for(int k=1;k<=2;++k) {
                    double edge[2];
                    for(int arm=0;arm<=1;++arm) {
                        int cross=(origin+N/2+(arm?1:-1)*k)/N;
                        edge[arm]=read([&](int q){return endpoints[k-1][arm][q];},cross);
                    }
                    double difference=edge[0]-edge[1];int ix=6+6*(k-1);
                    out[ix]+=mark*difference;out[ix+1]+=difference*difference;
                    out[ix+2]+=.5*beta*difference*obs[1];
                    out[ix+3]+=(edge[0]*edge[1]);
                    out[ix+4]+=.5*(corner.first*edge[1]+corner.second*edge[0]);
                    out[ix+5]+=.5*(corner.first*edge[0]+corner.second*edge[1]);
                }
            }
        }
        for(auto& x:out)x/=double(N*corners.size());
        return out;
    }
    void check(const slice::Box& box,Random& rng) const {
        auto f=box.initial(rng,true),saved=f;
        auto fs=force(f);
        auto close=[](double a,double b,double tol){if(std::abs(a-b)>tol)throw std::runtime_error("band force check");};
        std::vector<Q> omega(N*V);for(auto& g:omega)g=rng.haar();
        for(int e=1;e<4*N*V;e+=79){if(e%4==0)continue;
            int j=(e/4)%3;double h=1e-5;
            Q step{std::cos(h),0.,0.,0.};step[j+1]=std::sin(h);
            slice::put(f,2*e,mul(step,saved[2*e]));double plus=box.action(f);
            slice::put(f,2*e,mul(inverse(step),saved[2*e]));double minus=box.action(f);
            close((plus-minus)/(2*h),total(fs[e])[j],2e-7);slice::put(f,2*e,saved[2*e]);
        }
        smeared::SpatialAPE ape(L,N);
        auto a=measure(f,ape.apply(f,4),2.510363);
        auto ref=box.measure(ape.apply(f,4));
        for(int k=1;k<=2;++k) {
            close(a[6+6*(k-1)],ref[N/2-k][slice::F+slice::TRI+2],2e-10);
            close(a[7+6*(k-1)],ref[N/2-k][2*slice::F+slice::TRI+7],2e-10);
        }
        for(int at=0;at<N*V;++at)for(int mu=0;mu<4;++mu) {
            int edge=2*(4*at+mu);
            slice::put(f,edge,mul(omega[at],mul(f[edge],inverse(omega[next[at][mu]]))));
        }
        auto b=measure(f,ape.apply(f,4),2.510363);
        for(size_t i=0;i<a.size();++i)close(a[i],b[i],2e-10);
        if(seam!=1)close(a[0],0.,1e-13);
    }
};
}

#ifndef YM_BAND_CURRENT_LIBRARY
int main(int argc,char** argv) {
    const double beta=2.510363;
    if(argc==2&&std::string(argv[1])=="--check") {
        Random rng(43902061591);
        for(int kind=0;kind<3;++kind)band::Observer(6,6,2,kind).check(slice::Box(6,6,2,kind),rng);
        std::cout<<"All three positive torus seams: one-link action derivatives, local gauge covariance and both APE band endpoints verified.\n";
        return 0;
    }
    if(argc!=7){std::cerr<<"seam warm measured stride block seed\n";return 2;}
    int seam=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),block=std::stoi(argv[5]);auto seed=std::stoull(argv[6]);
    if(warm<0||count<=0||stride<=0||block<=0||count%(stride*block))return 2;
    slice::Box box(6,6,2,seam);band::Observer observer(6,6,2,seam);smeared::SpatialAPE ape(6,6);
    Random rng(seed);auto f=box.initial(rng,seed%2);band::Stats sum{};
    std::cout<<std::setprecision(13)<<"# L 6 N 6 beta "<<beta<<" seam "<<seam<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<"\n";
    for(int i=1;i<=warm+count;++i){
        box.sweep(f,beta,rng);int t=i-warm;if(t<=0||t%stride)continue;
        auto row=observer.measure(f,ape.apply(f,4),beta);
        for(size_t j=0;j<sum.size();++j)sum[j]+=row[j];
        if(t%(stride*block))continue;
        std::cout<<t;for(double& v:sum){std::cout<<' '<<v/block;v=0.;}std::cout<<'\n';
    }
}
#endif
