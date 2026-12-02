// Tangential and ordinary currents in the same original SU(2) Wilson film.
#define YM_BAND_CURRENT_LIBRARY
#include "mixed_band_current.cpp"

namespace magnetic {
using band::Face; using band::Vec; using band::inner; using band::add; using slice::Fields;
constexpr int L=6,N=6,V=216,edges=4*N*V;
constexpr double beta=2.510363,side_weight=.16;
using Stats=std::array<double,22>;
using Vectors=std::vector<Vec>;
Q plus(Q a,const Q& b,double gain=1.){for(int j=0;j<4;++j)a[j]+=gain*b[j];return a;}
Q times(Q q,double gain){for(double& x:q)x*=gain;return q;}
Vec scaled(Vec q,double gain){for(double& x:q)x*=gain;return q;}
Vec imag(const Q& q){return {q[1],q[2],q[3]};}
struct First {Q p,d;};
First multiply(const First& l,const First& r){
    return {mul(l.p,r.p),plus(mul(l.d,r.p),mul(l.p,r.d))};
}
int qi(int x,int y){return slice::mod(x,3)+3*slice::mod(y,3);}
int shift(int r,int dx,int dy,int dz=0){
    return slice::mod(r%L+dx,L)+L*(slice::mod(r/L%L+dy,L)+L*slice::mod(r/(L*L)+dz,L));
}
struct SliceTerms {double M=0,R=0,hm=0,mE=0,mS=0;};
struct Derivatives {
    std::array<SliceTerms,N> layer{};
    Vectors m,hm,electric,sign,vec_drift,p_sign;
    std::vector<Q> first; std::vector<double> norms;
    Derivatives():m(edges),hm(edges),electric(edges),sign(edges),vec_drift(edges),p_sign(edges),
                  first(2*edges),norms(edges){}
};
class Film {
    int seam;
    band::Observer core;
    std::vector<std::array<int,4>> next;
    std::vector<int> prev;
    std::vector<Face> plaquettes,squares;
    std::array<std::array<int,9>,V> translated{};
    std::vector<slice::Corner> corners;
    Face face(int a,int i,int j,int length) const {
        Face p; int left=a,right=a;
        std::array<int,4> other{};
        auto walk=[&](int& at,int mu){int e=2*(4*at+mu);at=next[at][mu];return e;};
        for(int k=0;k<length;++k)p.edge[p.size++]=walk(left,i);
        for(int k=0;k<length;++k)p.edge[p.size++]=walk(left,j);
        for(int k=0;k<length;++k)other[k]=walk(right,j);
        for(int k=0;k<length;++k)other[length+k]=walk(right,i);
        for(int k=2*length;k-->0;)p.edge[p.size++]=slice::rev(other[k]);
        if(left!=right)throw std::logic_error("open spatial face");
        return p;
    }
    static double trace(const Face& p,const Fields& f){
        Q g=identity;for(int j=0;j<p.size;++j)g=mul(g,f[p.edge[j]]);return g[0];
    }
    static double second(const Face& p,const Fields& f,const Derivatives& d){
        Q g=identity,dg{},ddg{};
        for(int j=0;j<p.size;++j){
            int edge=p.edge[j];const Q& link=f[edge];const Q& dl=d.first[edge];
            Q ng=mul(g,link);
            ddg=plus(plus(mul(ddg,link),mul(dg,dl),2.),ng,-d.norms[edge/2]);
            dg=plus(mul(dg,link),mul(g,dl));g=ng;
        }
        return ddg[0];
    }
    double magnetic_hessian(const Face& p,const Fields& f,Derivatives& d) const {
        std::array<First,5> pre,suf;
        pre[0]=suf[4]=First{identity,Q{}};
        for(int i=0;i<4;++i){int e=p.edge[i];pre[i+1]=multiply(pre[i],{f[e],d.first[e]});}
        for(int i=4;i-->0;){int e=p.edge[i];suf[i]=multiply({f[e],d.first[e]},suf[i+1]);}
        for(int i=0;i<4;++i){
            int e=p.edge[i],start=i+(e%2);
            const First& a=suf[start];const First& b=pre[start];
            add(d.hm[e/2],imag(plus(mul(a.d,b.p),mul(a.p,b.d))),e%2?1.:-1.);
        }
        return pre[4].p[0];
    }
    template<class F>
    double align(const slice::Corner& corner,int wrap,F value) const {
        double x=0.;
        for(int k=0;k<4;++k){
            int q=qi(corner.x[k]-wrap*(seam>=1),corner.y[k]-wrap*(seam==2));
            x+=(k==0||k==3?1.:-1.)*value(q);
        }
        return x;
    }
public:
    explicit Film(int kind):seam(kind),core(L,N,2,kind),next(N*V),prev(N*V){
        if(seam<0||seam>2)throw std::invalid_argument("positive seam");
        for(int a=0;a<N*V;++a){
            int r=a%V,t=a/V;
            next[a]={t+1<N?a+V:shift(r,2*(kind>=1),2*(kind==2)),
                     t*V+shift(r,1,0),t*V+shift(r,0,1),t*V+shift(r,0,0,1)};
            prev[next[a][0]]=a;
        }
        for(int r=0;r<V;++r)for(int x=0;x<3;++x)for(int y=0;y<3;++y)
            translated[r][qi(x,y)]=shift(r,2*x,2*y);
        for(int a=0;a<N*V;++a)for(int i=1;i<4;++i)for(int j=i+1;j<4;++j){
            plaquettes.push_back(face(a,i,j,1));squares.push_back(face(a,i,j,2));
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)for(bool swap:{false,true})for(int sx:{-1,1})for(int sy:{-1,1}){
            auto rot=[&](int a,int b){return std::array<int,2>{sx*(swap?b:a),sy*(swap?a:b)};};
            auto w=rot(e%2-d%2,e/2-d/2);if(w[0]!=(kind>=1)||w[1]!=(kind==2))continue;
            slice::Corner c{d==0||d==3?1:-1,e==0||e==3?1:-1,{},{}};
            for(int k=0;k<4;++k){auto q=rot(k%2-d%2,k/2-d/2);c.x[k]=q[0];c.y[k]=q[1];}
            corners.push_back(c);
        }
    }
    Derivatives curvature(const Fields& field) const {
        auto fs=core.force(field);Derivatives d;
        for(int e=0;e<edges;++e)if(e%4){
            auto& layer=d.layer[e/(4*V)];auto& m=d.m[e];m=fs[e].magnetic;
            d.norms[e]=inner(m,m);layer.R+=d.norms[e];
            Q gen{0.,m[0],m[1],m[2]};
            d.first[2*e]=mul(gen,field[2*e]);d.first[2*e+1]=times(mul(field[2*e+1],gen),-1);
            d.electric[e]=fs[e].before;add(d.electric[e],fs[e].after);
            d.sign[e]=fs[e].before;add(d.sign[e],fs[e].after,-1.);
            layer.mE+=inner(m,d.electric[e]);layer.mS+=inner(m,d.sign[e]);
        }
        for(size_t n=0;n<plaquettes.size();++n)d.layer[n/(3*V)].M+=magnetic_hessian(plaquettes[n],field,d);
        for(int e=0;e<edges;++e)if(e%4)d.layer[e/(4*V)].hm+=inner(d.m[e],d.hm[e]);
        for(int e=0;e<edges;++e)if(e%4){
            const auto& p=d.layer[e/(4*V)];double inv=1./(1+p.R),t=p.R*inv;
            d.p_sign[e]=scaled(d.sign[e],t);add(d.p_sign[e],d.m[e],-p.mS*inv);
            d.vec_drift[e]=scaled(d.electric[e],beta*t);
            add(d.vec_drift[e],d.hm[e],2*inv*inv-inv);
            add(d.vec_drift[e],d.m[e],(12*p.M-beta*p.mE)*inv+2*p.hm*inv*inv);
        }
        return d;
    }
    Stats measure(const Fields& field,const Fields& smooth) const {
        const auto d=curvature(field);std::vector<double> ref(squares.size());
        for(size_t i=0;i<ref.size();++i)ref[i]=trace(squares[i],smooth);
        using Directions=std::array<Vec,6>;
        std::vector<Directions> dirs(edges);
        auto total=[&](int e){Vec v=d.electric[e];add(v,d.m[e]);return v;};
        for(int a=0;a<N*V;++a)for(int mu=1;mu<4;++mu){
            int e=4*a+mu,p=prev[a],n=next[a][0];auto& out=dirs[e];
            out[0]=d.sign[e];out[1]=d.p_sign[e];
            out[2]=total(e);out[3]=d.vec_drift[e];
            out[4]=band::ad(inverse(field[8*p]),total(4*p+mu));
            add(out[4],band::ad(field[8*a],total(4*n+mu)));
            out[5]=band::ad(inverse(field[8*p]),d.vec_drift[4*p+mu]);
            add(out[5],band::ad(field[8*a],d.vec_drift[4*n+mu]));
        }
        Stats out{};
        for(int origin=0;origin<N;++origin){
            int center=(origin+N/2)%N,wrap=(origin+N/2)/N;
            const auto& p=d.layer[center];const double inv=1./(1+p.R);
            std::array<std::array<double,12>,9> corr{};
            for(int r=0;r<V;++r)for(int plane=0;plane<3;++plane){
                const auto& loop=squares[3*(center*V+r)+plane];
                std::array<double,12> row{};
                row[0]=band::evaluate(loop,field,[&](int e,const Vec& grad,int){
                    for(int j=0;j<6;++j)row[j+1]+=inner(grad,dirs[e][j]);
                });
                row[7]=second(loop,field,d);
                for(int k=1;k<=2;++k)for(int arm=0;arm<2;++arm){
                    int t=slice::mod(origin+N/2+(arm?1:-1)*k,N);
                    row[8+2*(k-1)+arm]=ref[3*(t*V+r)+plane];
                }
                for(int q=0;q<9;++q){
                    double w=ref[3*(origin*V+translated[r][q])+plane]/(3.*V);
                    for(int j=0;j<12;++j)corr[q][j]+=w*row[j];
                }
            }
            for(const auto& c:corners){
                auto pick=[&](int j,int cross){return align(c,cross,[&](int q){return corr[q][j];});};
                double score=pick(1,wrap)*(.5*beta),projected=pick(2,wrap)*(.5*beta);
                double mark=c.first-c.second;out[0]+=mark*score;out[1]+=mark*projected;
                double q=pick(0,wrap),f0=24*q-beta*pick(3,wrap),f0p=24*p.R*inv*q-pick(4,wrap)+inv*pick(7,wrap);
                for(int k=1;k<=2;++k){
                    int ix=2+9*(k-1);
                    double l=pick(8+2*(k-1),(origin+N/2-k)/N),r=pick(9+2*(k-1),(origin+N/2+k)/N);
                    double diff=l-r,w=k==2?side_weight:0.;
                    double f=f0-w*beta*pick(5,wrap),fp=f0p-w*pick(6,wrap);
                    out[ix]+=mark*diff;out[ix+1]+=diff*diff;
                    out[ix+2]+=diff*score;out[ix+3]+=diff*projected;
                    out[ix+4]+=f;out[ix+5]+=fp;out[ix+6]+=f*f;out[ix+7]+=fp*fp;out[ix+8]+=f*fp;
                }
                out[20]+=p.R;out[21]+=inv;
            }
        }
        for(double& x:out)x/=N*corners.size();
        return out;
    }
    void check() const;
#ifdef YM_MAGNETIC_TRACE_CHECK
    void check_divergence() const;
#endif
};
}

int main(int argc,char** argv){
    using namespace magnetic;
#ifdef YM_MAGNETIC_TRACE_CHECK
    if(argc==2&&std::string(argv[1])=="--div-check"){for(int c=0;c<3;++c)Film(c).check_divergence();return 0;}
#endif
    if(argc==2&&std::string(argv[1])=="--check"){for(int c=0;c<3;++c)Film(c).check();return 0;}
    if(argc!=7){std::cerr<<"seam warm measured stride block seed\n";return 2;}
    int c=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]),block=std::stoi(argv[5]);
    if(warm<0||stride<=0||block<=0||count<=0||count%(stride*block))return 2;
    auto seed=std::stoull(argv[6]);Random rng(seed);slice::Box box(L,N,2,c);Film film(c);
    smeared::SpatialAPE ape(L,N);auto f=box.initial(rng,seed%2);Stats sums{};
    std::cout<<std::setprecision(13)<<"# L 6 N 6 beta "<<beta<<" seam "<<c<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<" weight "<<side_weight<<"\n";
    for(int it=1;it<=warm+count;++it){
        box.sweep(f,beta,rng);int t=it-warm;if(t<=0||t%stride)continue;
        auto row=film.measure(f,ape.apply(f,4));
        for(size_t i=0;i<sums.size();++i)sums[i]+=row[i];
        if(t%(stride*block))continue;
        std::cout<<t;for(double& x:sums){std::cout<<' '<<x/block;x=0.;}std::cout<<'\n';
    }
}

namespace magnetic {
void Film::check() const {
    Random rng(48601130217+seam);slice::Box box(L,N,2,seam);smeared::SpatialAPE ape(L,N);
    auto f=box.initial(rng,true),smooth=ape.apply(f,4);auto d=curvature(f);
    auto close=[](double actual,double expected,double tol,const char* label){
        if(std::abs(actual-expected)>tol)throw std::runtime_error(std::string(label)+" "+std::to_string(actual)+" "+std::to_string(expected));
    };
    auto obs=measure(f,smooth);auto old=core.measure(f,smooth,beta);
    close(obs[0],old[0],1e-10,"unprojected A");
    for(int k=1;k<=2;++k){
        int ix=2+9*(k-1),other=6+6*(k-1);double w=k==2?side_weight:0.;
        for(int j=0;j<3;++j)close(obs[ix+j],old[other+j],1e-11,"archived endpoint");
        close(obs[ix+4],old[1]+w*old[2],1e-10,"unprojected F");
        close(obs[ix+6],old[3]+2*w*old[4]+w*w*old[5],1e-10,"unprojected D");
    }
    std::vector<Q> gauge(N*V);for(Q& g:gauge)g=rng.haar();auto transformed=f;
    for(int a=0;a<N*V;++a)for(int j=0;j<4;++j){
        int e=2*(4*a+j);
        slice::put(transformed,e,mul(gauge[a],mul(f[e],inverse(gauge[next[a][j]]))));
    }
    auto gauge_obs=measure(transformed,ape.apply(transformed,4));
    for(unsigned j=0;j<obs.size();++j)close(obs[j],gauge_obs[j],3e-10,"gauge scalar");
    auto gd=curvature(transformed);
    for(int e=0;e<edges;++e)if(e%4){
        auto equiv=band::ad(gauge[e/4],d.vec_drift[e]);
        for(int j=0;j<3;++j)close(gd.vec_drift[e][j],equiv[j],2e-10,"gauge drift");
    }
    for(int t=0;t<N;++t){
        double val=0.;for(int e=4*t*V;e<4*(t+1)*V;++e)if(e%4)val+=inner(d.p_sign[e],d.m[e]);
        close(val,0.,1e-9,"magnetic tangency");
    }
    auto turned=[&](double angle){
        auto g=f;
        for(int e=0;e<edges;++e)if(e%4){
            double n=std::sqrt(d.norms[e]);double s=n>0.?std::sin(angle*n)/n:angle;
            auto m=d.m[e];Q rot{std::cos(angle*n),s*m[0],s*m[1],s*m[2]};
            slice::put(g,2*e,mul(rot,f[2*e]));
        }
        return g;
    };
    double step=.0008;auto pos=turned(step),neg=turned(-step),pos2=turned(2*step),neg2=turned(-2*step);
    auto p=core.force(pos),n=core.force(neg),p2=core.force(pos2),n2=core.force(neg2);
    double grad_err=0.,hess_err=0.;
    for(int e=0;e<edges;++e)if(e%4)for(int j=0;j<3;++j){
        double diff=(8*(p[e].magnetic[j]-n[e].magnetic[j])-(p2[e].magnetic[j]-n2[e].magnetic[j]))/(12*step);
        grad_err=std::max(grad_err,std::abs(diff-d.hm[e][j]));
    }
    for(const auto& face:squares){
        double q=trace(face,f);
        double diff=(16*((trace(face,pos)-q)+(trace(face,neg)-q))-((trace(face,pos2)-q)+(trace(face,neg2)-q)))/(12*step*step);
        hess_err=std::max(hess_err,std::abs(diff-second(face,f,d)));
    }
    close(grad_err,0.,1e-7,"analytic H_M m");close(hess_err,0.,7e-7,"analytic square Hessian");
    f=box.initial(rng,false);int center=3*V;
    slice::put(f,2,Q{-1.,0.,0.,0.});
    int e=4*center+1,e2=4*(center+3*L*L)+1;
    slice::put(f,2*e,Q{0.,0.,0.,1.});slice::put(f,2*e2,Q{0.,0.,0.,1.});
    smooth=ape.apply(f,4);Vectors v(edges);auto raw=curvature(f);
    for(int r=0;r<V;++r)for(int pl=0;pl<3;++pl){
        double w=0.;
        for(int k=0;k<4;++k)w+=(k==0||k==3?1.:-1.)*trace(squares[3*shift(r,2*(k%2),2*(k/2))+pl],smooth);
        band::evaluate(squares[3*(center+r)+pl],f,[&](int index,const Vec& g,int){add(v[index],g,w/(3.*V));});
    }
    close(raw.m[e][2],-4,1e-12,"magnetic edge 1");close(raw.m[e2][2],-4,1e-12,"magnetic edge 2");
    close(v[e][2],12./(3*V),1e-12,"nonzero current edge");close(v[e2][2],0.,1e-12,"noncollinear current");
    std::cout<<std::setprecision(10)<<"seam "<<seam<<" max fourth-order errors "<<grad_err<<' '<<hess_err
             <<" witness m "<<raw.m[e][2]<<' '<<raw.m[e2][2]<<" v "<<v[e][2]<<' '<<v[e2][2]<<'\n';
}
}

#ifdef YM_MAGNETIC_TRACE_CHECK
namespace magnetic {
void Film::check_divergence() const {
    Random rng(49664118317+seam);slice::Box box(L,N,2,seam);smeared::SpatialAPE ape(L,N);
    Fields base=box.initial(rng,true),moved=base,smooth=ape.apply(base,4);auto d=curvature(base);
    constexpr int n=4*V;Vectors center_v(n);
    std::array<double,3*V> coeff{};double q=0.,hmq=0.;
    for(int i=0;i<3*V;++i){
        int r=i/3,pl=i%3;
        coeff[i]=align(corners[0],1,[&](int a){return trace(squares[3*(3*V+translated[r][a])+pl],smooth);})/(3.*V);
        q+=coeff[i]*band::evaluate(squares[i],base,[&](int e,const Vec& g,int){add(center_v[e],g,coeff[i]);});
        hmq+=coeff[i]*second(squares[i],base,d);
    }
    // Center at t=0. The preceding transported neighbor crosses the actual shifted seam.
    for(int t:{0,N-1}){
        Vectors m0(d.m.begin()+t*n,d.m.begin()+(t+1)*n),v0=center_v,my(n),vy(n);
        if(t)for(int r=0;r<V;++r)for(int mu=1;mu<4;++mu){
            int site=t*V+r;v0[4*r+mu]=band::ad(base[8*site],center_v[4*next[site][0]+mu]);
        }
        std::array<std::vector<int>,n> mag_inc,q_inc;
        for(int j=0;j<3*V;++j){
            int i=t*3*V+j;
            for(int k=0;k<4;++k)mag_inc[(plaquettes[i].edge[k]/2)%n].push_back(i);
            if(!t)for(int k=0;k<8;++k)q_inc[squares[j].edge[k]/2].push_back(j);
        }
        auto& h=d.layer[t];double inv=1./(1+h.R),analytic=t?0.:-24*q*h.R*inv-hmq*inv;
        for(int e=0;e<n;++e)if(e%4){
            Vec divp=d.vec_drift[t*n+e];
            add(divp,d.electric[t*n+e],-beta*h.R*inv);add(divp,m0[e],beta*h.mE*inv);
            analytic+=inner(v0[e],divp);
        }
        double direct=0.;
        for(int e=0;e<n;++e)if(e%4)for(int j=0;j<3;++j){
            auto component=[&](double s){
                Q a{std::cos(s),0.,0.,0.};a[1+j]=std::sin(s);
                int id=2*(t*n+e);slice::put(moved,id,mul(a,base[id]));
                my=m0;vy=v0;
                auto change=[&](Vectors& v,const Face& face,double w){
                    band::evaluate(face,base,[&](int at,const Vec& g,int){add(v[at%n],g,-w);});
                    band::evaluate(face,moved,[&](int at,const Vec& g,int){add(v[at%n],g,w);});
                };
                for(int index:mag_inc[e])change(my,plaquettes[index],1.);
                for(int index:q_inc[e])change(vy,squares[index],coeff[index]);
                double r=0.,dot_mv=0.;
                for(int k=0;k<n;++k)if(k%4){r+=inner(my[k],my[k]);dot_mv+=inner(my[k],vy[k]);}
                slice::put(moved,id,base[id]);
                return (r*vy[e][j]-dot_mv*my[e][j])/(1+r);
            };
            double eps=.0006;
            direct+=(8*(component(eps)-component(-eps))-(component(2*eps)-component(-2*eps)))/(12*eps);
        }
        double err=std::abs(direct-analytic);
        if(err>2e-8)throw std::runtime_error("full coordinate Haar divergence check");
        std::cout<<std::setprecision(12)<<"seam "<<seam<<" t "<<t<<" exact "<<analytic
                 <<" finite_difference "<<direct<<" abs_error "<<err<<'\n';
    }
}
}
#endif
