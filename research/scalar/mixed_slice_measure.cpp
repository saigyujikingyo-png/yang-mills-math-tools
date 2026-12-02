// Actual four-link Wilson faces on a periodically translated time torus.
#define main original_slab_sampler_main
#include "../slabs/heatbath.cpp"
#undef main

namespace slice {
constexpr int F=4, TRI=10, COLS=2*(F+TRI);
using Fields=std::vector<Q>;
using Vector=std::array<double,F>;
using Moments=std::array<double,COLS>;
using Loop4=std::array<int,4>;
struct Corner { int first,second; std::array<int,4> x,y; };
struct Paths { std::array<std::array<int,3>,6> rest{}; int count=0; };
int rev(int e) {return e^1;}
void put(Fields& f,int e,const Q& v) {f[e]=v; f[rev(e)]=inverse(v);}
int mod(int x,int n) {int z=x%n;return z<0?z+n:z;}

class Box {
    int L,N,V,s,kind;
    std::vector<std::array<int,4>> next;
    std::vector<Loop4> faces;
    std::vector<Paths> paths;
    std::vector<std::array<int,9>> translate;
    std::vector<std::array<std::complex<double>,2>> phase;
    std::array<std::array<std::complex<double>,2>,9> shift_phase;
    std::vector<Corner> corners;
    int step(int x,int dir) const {
        int d=dir==1?1:(dir==2?L:L*L);
        return x+d*((x/d)%L==L-1?1-L:1);
    }
    int displacement(int x,int ix,int iy) const {
        for(int k=0;k<mod(ix*s,L);++k)x=step(x,1);
        for(int k=0;k<mod(iy*s,L);++k)x=step(x,2);
        return x;
    }
    int wrap(int x) const {return displacement(x,kind>=1,kind==2);}
    int id(int site,int mu) const {return 2*(4*site+mu);}
    static int qi(int x,int y) {return mod(x,3)+3*mod(y,3);}
    std::complex<double> root(int m) const {return std::polar(1.,2.*std::acos(-1.)*m/L);}
    void add(Loop4 l) {
        faces.push_back(l);
        for(int i=0;i<4;++i) {
            auto& p=paths[l[i]/2];
            if(p.count==6)throw std::runtime_error("Wilson multiplicity");
            int a=l[(i+1)%4],b=l[(i+2)%4],c=l[(i+3)%4];
            p.rest[p.count++]=l[i]%2?std::array<int,3>{a,b,c}:std::array<int,3>{rev(c),rev(b),rev(a)};
        }
    }
    Q staple(const Fields& f,int i) const {
        Q h{};
        for(auto p:paths[i].rest) {
            Q q=mul(mul(f[p[0]],f[p[1]]),f[p[2]]);
            for(int j=0;j<4;++j)h[j]+=q[j];
        }
        return h;
    }
public:
    Box(int l,int n,int distance,int seam):L(l),N(n),V(l*l*l),s(distance),kind(seam),
        next(N*V),paths(4*N*V),translate(V),phase(V) {
        if(L<3 || N<3 || s*3!=L || kind<0 || kind>2) throw std::invalid_argument("a nontrivial order-three shift is required");
        for(int t=0;t<N;++t)for(int x=0;x<V;++x){
            int a=t*V+x;
            next[a][0]=t+1<N?a+V:wrap(x);
            for(int i=1;i<4;++i)next[a][i]=t*V+step(x,i);
        }
        for(int a=0;a<N*V;++a)for(int i=0;i<4;++i)for(int j=i+1;j<4;++j) {
            if(next[next[a][i]][j]!=next[next[a][j]][i]) throw std::runtime_error("open face");
            add({id(a,i),id(next[a][i],j),rev(id(next[a][j],i)),rev(id(a,j))});
        }
        for(auto& p:paths)if(p.count!=6)throw std::runtime_error("incomplete staple");
        for(int x=0;x<V;++x){
            int x1=x%L,x2=x/L%L;
            phase[x]={root(-x1-x2),root(-x1+x2)};
            for(int j=0;j<3;++j)for(int i=0;i<3;++i)translate[x][qi(i,j)]=displacement(x,i,j);
        }
        for(int j=0;j<3;++j)for(int i=0;i<3;++i)shift_phase[qi(i,j)]={root(s*(i+j)),root(s*(i-j))};
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)
        for(int swap=0;swap<2;++swap)for(int sx:{-1,1})for(int sy:{-1,1}) {
            auto rotate=[=](int x,int y) {return swap?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y};};
            auto w=rotate((e%2)-(d%2),e/2-d/2);
            if(w[0]!=(kind>=1)||w[1]!=(kind==2))continue;
            Corner c{(d==0||d==3)?1:-1,(e==0||e==3)?1:-1,{},{}};
            for(int k=0;k<4;++k){auto q=rotate(k%2-d%2,k/2-d/2);c.x[k]=q[0];c.y[k]=q[1];}
            corners.push_back(c);
        }
        if(corners.size()!=size_t(kind==0?32:(kind==1?16:8)))throw std::runtime_error("corner counts");
    }
    Fields initial(Random& r,bool hot) const {
        Fields f(2*paths.size());
        for(int e=0;e<int(f.size());e+=2)put(f,e,hot?r.haar():identity);
        return f;
    }
    void sweep(Fields& f,double beta,Random& rng) const {
        for(int i=0;i<int(paths.size());++i) {
            Q h=staple(f,i);double r=std::sqrt(dot(h,h));
            if(r<1e-14)put(f,2*i,rng.haar());
            else {for(double& v:h)v/=r; put(f,2*i,mul(h,rng.central(beta*r)));}
        }
    }
    double action(const Fields& f) const {
        double p=0;for(auto l:faces)p+=mul(mul(f[l[0]],f[l[1]]),mul(f[l[2]],f[l[3]]))[0];
        return p;
    }
    double halftrace(const Fields& f,int a,int i,int j,int side) const {
        auto along=[&](int& at,int axis) {
            Q z=f[id(at,axis)];at=next[at][axis];
            if(side==2){z=mul(z,f[id(at,axis)]);at=next[at][axis];}
            return z;
        };
        int left=a,right=a;
        Q u=along(left,i),v=along(right,j);
        u=mul(u,along(left,j));v=mul(v,along(right,i));
        return dot(u,v);
    }
    std::vector<Moments> measure(const Fields& f) const {
        using Cx=std::complex<double>;
        std::vector<std::array<Vector,9>> cross(N*N);
        for(int side=1;side<=2;++side) for(int i=1;i<4;++i)for(int j=i+1;j<4;++j){
            std::vector<double> data(N*V);
            std::vector<std::array<Cx,2>> modes(N);
            for(int t=0;t<N;++t){
                double mean=0;
                for(int r=0;r<V;++r) {data[t*V+r]=halftrace(f,t*V+r,i,j,side);mean+=data[t*V+r]/V;}
                for(int r=0;r<V;++r) {
                    double val=(data[t*V+r]-=mean);
                    for(int k=0;k<2;++k)modes[t][k]+=val*phase[r][k]/double(V);
                }
            }
            for(int a=0;a<N;++a)for(int b=0;b<=a;++b)for(int q=0;q<9;++q){
                double corr=0,low=0;
                for(int r=0;r<V;++r)corr+=data[a*V+r]*data[b*V+translate[r][q]];
                for(int k=0;k<2;++k)low+=std::real(std::conj(modes[a][k])*modes[b][k]*shift_phase[q][k]);
                int full=2*(side-1),lo=full+1;
                cross[a*N+b][q][full]+=corr/(3*V);cross[a*N+b][q][lo]+=2*low/3;
                if(a!=b){int qr=qi(-q%3,-q/3);cross[b*N+a][qr][full]+=corr/(3*V);cross[b*N+a][qr][lo]+=2*low/3;}
            }
        }
        std::vector<Moments> result(N/2+1);
        for(int lag=0;lag<=N/2;++lag)for(int origin=0;origin<N;++origin)for(int dir:{-1,1})for(const Corner& c:corners){
            auto witness=[&](int b){
                int time=origin+dir*b,period=(time-mod(time,N))/N;
                auto& table=cross[mod(time,N)*N+origin];
                Vector h{};
                for(int k=0;k<4;++k) {
                    int q=qi(dir*c.x[k]-period*(kind>=1),dir*c.y[k]-period*(kind==2));
                    int sign=(k==0||k==3)?1:-1;
                    for(int u=0;u<F;++u)h[u]+=sign*table[q][u];
                }
                return h;
            };
            auto left=witness(lag),right=witness(N-lag);
            auto& m=result[lag];
            for(int u=0;u<F;++u){
                m[u]+=.5*(c.first*left[u]+c.second*right[u]);
                m[F+TRI+u]+=(c.first-c.second)*(left[u]-right[u]);
            }
            int ix=0;
            for(int u=0;u<F;++u)for(int v=u;v<F;++v,++ix){
                m[F+ix]+=.5*(left[u]*left[v]+right[u]*right[v]);
                m[2*F+TRI+ix]+=(left[u]-right[u])*(left[v]-right[v]);
            }
        }
        for(auto& line:result)for(double& x:line)x/=2*N*corners.size();
        return result;
    }
    void check(Random& rng) const {
        Fields f=initial(rng,true),g=f,rot=f;std::vector<Q> t(N*V);for(auto& h:t)h=rng.haar();
#ifdef YM_MIXED_SLICE_EXTENDED_CHECK
        Fields ref=f;
        auto reflect_site=[&](int a){
            int time=a/V,r=a%V;
            int spatial=mod(-r%L,L)+L*mod(-(r/L%L),L)+L*L*(r/(L*L));
            if(time)spatial=displacement(spatial,-int(kind>=1),-int(kind==2));
            return mod(-time,N)*V+spatial;
        };
#endif
        for(int a=0;a<N*V;++a)for(int mu=0;mu<4;++mu){
            int e=id(a,mu);put(g,e,mul(mul(t[a],f[e]),inverse(t[next[a][mu]])));
            put(rot,e,f[id(next[a][0],mu)]);
#ifdef YM_MIXED_SLICE_EXTENDED_CHECK
            int reflected=mu==3?id(reflect_site(a),mu):rev(id(reflect_site(next[a][mu]),mu));
            put(ref,e,f[reflected]);
#endif
        }
        auto close=[](double a,double b){if(std::abs(a-b)>1e-9)throw std::runtime_error("Wilson or measurement check failed");};
        close(action(f),action(g));close(action(f),action(rot));
        auto m=measure(f),mg=measure(g),mr=measure(rot);
        for(size_t b=0;b<m.size();++b)for(int j=0;j<COLS;++j){close(m[b][j],mg[b][j]);close(m[b][j],mr[b][j]);}
#ifdef YM_MIXED_SLICE_EXTENDED_CHECK
        close(action(f),action(ref));
        auto mf=measure(ref);
        for(size_t b=0;b<m.size();++b)for(int j=0;j<COLS;++j){
            close(m[b][j],mf[b][j]);
            if(kind!=1&&j>=F+TRI&&j<2*F+TRI)close(m[b][j],0.);
        }
#endif
        if(N%2==0)for(int j=F+TRI;j<COLS;++j)close(m.back()[j],0.);
        for(int index=0;index<int(paths.size());++index){
            Q old=f[2*index],z=rng.haar(),h=staple(f,index);double before=action(f);
            put(f,2*index,z);close(action(f)-before,dot(h,z)-dot(h,old));
        }
    }
};
}

#ifndef YM_MIXED_SLICE_LIBRARY
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--check"){
        Random rng(38219753);
        for(int n:{3,6})for(int c=0;c<3;++c)slice::Box(n,n,n/3,c).check(rng);
        std::cout<<"all six Wilson seams: every staple, local gauge, shifted time origin and midpoint checked\n";return 0;
    }
    if(argc!=11){std::cerr<<"L N beta shift seam warm measured stride block_saved seed (hot if odd seed)\n";return 2;}
    int l=std::stoi(argv[1]),n=std::stoi(argv[2]),s=std::stoi(argv[4]),c=std::stoi(argv[5]);
    int warm=std::stoi(argv[6]),count=std::stoi(argv[7]),stride=std::stoi(argv[8]),block=std::stoi(argv[9]);
    uint64_t seed=std::stoull(argv[10]);double beta=std::stod(argv[3]);
    if(warm<0||count<=0||stride<=0||block<=0||count%(block*stride))throw std::invalid_argument("incomplete block");
    slice::Box lattice(l,n,s,c);Random rng(seed);auto field=lattice.initial(rng,seed%2);
    std::cout<<std::setprecision(12)<<"# L "<<l<<" N "<<n<<" beta "<<beta<<" shift "<<s<<" class "<<c
             <<" warm "<<warm<<" count "<<count<<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<"\n";
    std::vector<slice::Moments> sum(n/2+1);double plaq=0;
    for(int sweep=1;sweep<=warm+count;++sweep){
        lattice.sweep(field,beta,rng);
        int t=sweep-warm;if(t<=0||t%stride)continue;
        auto m=lattice.measure(field);plaq+=lattice.action(field)/(6*l*l*l*n);
        for(size_t b=0;b<m.size();++b)for(int k=0;k<slice::COLS;++k)sum[b][k]+=m[b][k];
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<plaq/block; plaq=0;
        for(auto& line:sum)for(double& y:line){std::cout<<' '<<y/block;y=0;}
        std::cout<<'\n';
    }
}
#endif
