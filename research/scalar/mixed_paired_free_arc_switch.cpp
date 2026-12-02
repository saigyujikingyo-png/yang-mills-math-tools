// One shared temporal layer switches a genuine Wilson circle and free Wilson arc.
#define YM_SEWN_NO_MAIN
#include "mixed_paired_sewn.cpp"

namespace sw {
using sewn::Field;
using sewn::Plaquette;
constexpr int L=12,N=6,V=L*L*L;
constexpr double beta=2.299188;
using Slice=std::vector<std::array<Q,3>>;
using Frame=std::vector<Q>;
struct Inc {std::array<std::array<int,3>,6> paths{};int size=0;};
int step(int x,int d,int sign=1){
    int a=d==0?1:(d==1?L:L*L),i=x/a%L;return x+a*((i+sign+L)%L-i);
}
int par(int x){return (x%L+x/L%L+x/(L*L))&1;}
void add(Q& a,const Q& b){for(int j=0;j<4;++j)a[j]+=b[j];}

class Sheet {
    std::vector<Plaquette> faces;
    std::vector<Inc> inc;
    std::vector<int> active;
public:
    explicit Sheet(bool closed):inc(4*N*V){
        sewn::Box box(L,N);
        box.ordinary_faces(false,[&](Plaquette p,int t,int,int i,int){
            if(t>=N||(!closed&&t==N-1&&i==0))return;
            faces.push_back(p);
            for(int k=0;k<4;++k){
                int a=p[(k+1)%4],b=p[(k+2)%4],c=p[(k+3)%4];auto& row=inc[p[k]/2];
                if(row.size>=6)throw std::runtime_error("wrong Wilson degree");
                row.paths[row.size++]=(p[k]&1)?std::array<int,3>{a,b,c}:std::array<int,3>{c^1,b^1,a^1};
            }
        });
        for(int t=0;t<N;++t)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
            int e=4*(t*V+x)+d;
            int want=closed?6:(d==0?(t<N-1?6:0):((t==0||t==N-1)?5:6));
            if(inc[e].size!=want)throw std::logic_error("edge incidence");
            if(want)active.push_back(e);
        }
        if(faces.size()!=size_t(3*V*(2*N-(!closed)))||active.size()!=size_t(V*(4*N-(!closed))))
            throw std::logic_error("sheet counts");
    }
    Field initial(Random& rng,bool hot)const{
        Field f(2*inc.size(),identity);
        if(hot)for(int e:active)sewn::install(f,2*e,rng.haar());
        return f;
    }
    void sweep(Field& f,Random& rng)const{
        for(int e:active){
            Q h{};const auto& row=inc[e];
            for(int j=0;j<row.size;++j){auto p=row.paths[j];add(h,mul(mul(f[p[0]],f[p[1]]),f[p[2]]));}
            double k=std::sqrt(dot(h,h));
            if(k==0){sewn::install(f,2*e,rng.haar());continue;}
            for(auto& v:h)v/=k;
            sewn::install(f,2*e,mul(h,rng.central(beta*k)));
        }
    }
    double action(const Field& f)const{
        double sum=0;for(const auto& p:faces)sum+=sewn::value(f,p);return sum;
    }
};

Slice spatial(const Field& f,int t){
    Slice a(V);for(int x=0;x<V;++x)for(int d=0;d<3;++d)a[x][d]=f[2*(4*(t*V+x)+d+1)];return a;
}
Frame temporal(const Field& f,int t){
    Frame q(V);for(int x=0;x<V;++x)q[x]=f[8*(t*V+x)];return q;
}
Slice transformed(const Slice& a,const Frame& h){
    Slice b(V);
    for(int x=0;x<V;++x)for(int d=0;d<3;++d)b[x][d]=mul(mul(h[x],a[x][d]),inverse(h[step(x,d)]));
    return b;
}
Frame tree(const Slice& a,const Slice& b,const Q& root){
    Frame h(V);h[0]=root;
    for(int x=1;x<V;++x){
        int d=x%L?0:(x/L%L?1:2),p=step(x,d,-1);
        h[x]=normalized(mul(mul(inverse(a[p][d]),h[p]),b[p][d]));
    }
    return h;
}
Q field_sum(const Slice& lower,const Slice& target,const Frame& q,int x){
    Q a{};
    for(int d=0;d<3;++d){
        int y=step(x,d,-1);
        add(a,mul(mul(lower[x][d],q[step(x,d)]),inverse(target[x][d])));
        add(a,mul(mul(inverse(lower[y][d]),q[y]),target[y][d]));
    }
    return a;
}
void align(const Slice& a,const Slice& b,Frame& h){
    for(int i=0;i<4;++i)for(int color=0;color<2;++color)for(int x=0;x<V;++x)if(par(x)==color){
        Q sum=field_sum(a,b,h,x);
        if(dot(sum,sum)>1e-26)h[x]=normalized(sum);
    }
}
double logz(double square){
    double x=.25*square,term=1,sum=0;
    for(int k=1;k<=40;++k){
        term*=x/(k*(k+1.));sum+=term;
        if(term<1e-17*(1+sum))break;
    }
    return std::log1p(sum);
}
struct Weights {double action=0;std::array<double,2> integrated{};};
Weights weights(const Slice& lower,const Slice& target,const Frame& q){
    Weights out;
    for(int x=0;x<V;++x){
        for(int d=0;d<3;++d)
            out.action+=dot(mul(q[x],target[x][d]),mul(lower[x][d],q[step(x,d)]));
        Q local=field_sum(lower,target,q,x);
        out.integrated[par(x)]+=logz(beta*beta*dot(local,local));
    }
    return out;
}
double agreement(const Slice& a,const Slice& b){
    double s=0;for(int x=0;x<V;++x)for(int d=0;d<3;++d)s+=dot(a[x][d],b[x][d]);
    return s/(3*V);
}
Frame random_frame(Random& rng){Frame f(V);for(auto& q:f)q=rng.haar();return f;}
double natural_open(const Field& circle,const Field& arc,const Frame& bridge){
    // Direct twelve-slice free geometry, with eleven internal temporal layers.
    auto link=[&](int t,int x,int mu){
        if(t==N-1&&mu==0)return bridge[x];
        return (t<N?circle:arc)[2*(4*((t%N)*V+x)+mu)];
    };
    double s=0;
    for(int t=0;t<2*N;++t)for(int x=0;x<V;++x){
        for(int i=0;i<3;++i)for(int j=i+1;j<3;++j)
            s+=dot(mul(link(t,x,i+1),link(t,step(x,i),j+1)),
                   mul(link(t,x,j+1),link(t,step(x,j),i+1)));
        if(t==2*N-1)continue;
        for(int d=0;d<3;++d)
            s+=dot(mul(link(t,x,0),link(t+1,x,d+1)),mul(link(t,x,d+1),link(t,step(x,d),0)));
    }
    return s;
}
void check(){
    Random rng(188921173);Sheet closed(true),open(false);
    auto c=closed.initial(rng,true),a=open.initial(rng,true);
    auto x=spatial(c,0),y=spatial(c,N-1),u=spatial(a,0);auto q=temporal(c,N-1);
    auto h=random_frame(rng),gx=random_frame(rng),gy=random_frame(rng),gu=random_frame(rng);
    auto xg=transformed(x,gx),yg=transformed(y,gy),ug=transformed(u,gu);
    Frame qg(V),hg(V);
    for(int i=0;i<V;++i){
        qg[i]=mul(mul(gy[i],q[i]),inverse(gx[i]));
        hg[i]=mul(mul(gx[i],h[i]),inverse(gu[i]));
    }
    double gauge=0,layout=0,alignment=0,conditional=0;
    auto d=weights(y,x,q),dg=weights(yg,xg,qg);
    std::array<Frame,3> hs{h,tree(x,u,h[0]),Frame{}},hgs{hg,tree(xg,ug,hg[0]),Frame{}};
    hs[2]=hs[1];hgs[2]=hgs[1];align(x,u,hs[2]);align(xg,ug,hgs[2]);
    double prior=closed.action(c)+open.action(a);
    for(int k=0;k<3;++k){
        auto v=transformed(u,hs[k]),vg=transformed(ug,hgs[k]);
        auto n=weights(y,v,q),ng=weights(yg,vg,qg);
        Frame bridge(V);for(int i=0;i<V;++i)bridge[i]=mul(q[i],hs[k][i]);
        layout=std::max(layout,std::abs(natural_open(c,a,bridge)-prior-n.action+d.action));
        gauge=std::max({gauge,std::abs(ng.action-n.action),std::abs(dg.action-d.action)});
        std::array<double,2> summed{};
        for(int i=0;i<V;++i){Q b=field_sum(y,v,q,i);summed[par(i)]+=dot(b,q[i]);}
        for(int p=0;p<2;++p){
            gauge=std::max({gauge,std::abs(ng.integrated[p]-n.integrated[p]),
                            std::abs(dg.integrated[p]-d.integrated[p])});
            conditional=std::max(conditional,std::abs(summed[p]-n.action));
        }
        if(k==1)for(int i=1;i<V;++i){
            int dir=i%L?0:(i/L%L?1:2),p=step(i,dir,-1);
            for(int j=0;j<4;++j)alignment=std::max(alignment,std::abs(v[p][dir][j]-x[p][dir][j]));
        }
    }
    if(agreement(x,transformed(u,hs[2]))+1e-12<agreement(x,transformed(u,hs[1])))
        throw std::logic_error("alignment must not decrease");
    for(double k:{.01,.5,3.,6*beta})
        if(std::abs(logz(k*k)-std::log(2*std::cyl_bessel_i(1.,k)/k))>3e-14)
            throw std::logic_error("SU(2) Haar integration");
    std::cout<<std::setprecision(12)<<"faces "<<69*V<<" active links "<<47*V<<" gauge "<<gauge
             <<" direct long geometry "<<layout<<" tree "<<alignment<<" color sum "<<conditional<<"\n";
    if(std::max({gauge,layout,alignment,conditional})>2e-9)
        throw std::logic_error("invalid augmented gauge, open geometry, or checker integration");
}
void run(int id){
    if(id<0||id>=8)throw std::runtime_error("pair 0..7");
    Random rc(2263471819703ULL+271463*id),ra(7701943013351ULL+373793*id),
           rf(5537241980091ULL+317399*id);
    Sheet circle(true),arc(false);
    auto c=circle.initial(rc,(id%4)/2),a=arc.initial(ra,id%2);
    for(int j=0;j<(id<4?256:512);++j){circle.sweep(c,rc);arc.sweep(a,ra);}
    std::cout<<std::setprecision(16)<<"pair,record,sd,zd_even,zd_odd";
    for(auto name:{"haar","tree","aligned"})std::cout<<",sn_"<<name<<",zn_even_"<<name<<",zn_odd_"<<name<<",match_"<<name;
    std::cout<<'\n';
    for(int i=0;i<192;++i){
        for(int j=0;j<4;++j){circle.sweep(c,rc);arc.sweep(a,ra);}
        auto x=spatial(c,0),y=spatial(c,N-1),u=spatial(a,0);auto q=temporal(c,N-1);
        auto d=weights(y,x,q);
        std::cout<<id<<','<<i<<','<<d.action<<','<<d.integrated[0]<<','<<d.integrated[1];
        auto h=random_frame(rf);auto root=h[0];
        for(int k=0;k<3;++k){
            if(k==1)h=tree(x,u,root);
            if(k==2)align(x,u,h);
            auto v=transformed(u,h);auto n=weights(y,v,q);
            std::cout<<','<<n.action<<','<<n.integrated[0]<<','<<n.integrated[1]<<','<<agreement(x,v);
        }
        std::cout<<'\n';
    }
}
}
int main(int argc,char** argv){
    if(argc!=2)throw std::invalid_argument("check or pair");
    if(std::string(argv[1])=="check")sw::check();else sw::run(std::stoi(argv[1]));
}
