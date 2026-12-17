// Sample rows of two Hessians on the product of round S^3's.
// Includes an unwindowed control f=H0 g built out of Wilson words.
#include "loops.hpp"
constexpr V axes[3]={{1,0,0},{0,1,0},{0,0,1}};
struct Matrix {
    V col[3];
    void add(int i,V v){col[i]=col[i]+v;}
    V apply(V a) const{return col[0]*a.x+col[1]*a.y+col[2]*a.z;}
    double dot(const Matrix& m)const{
        return col[0].dot(m.col[0])+col[1].dot(m.col[1])+col[2].dot(m.col[2]);
    }
};
struct Block {
    bool used;
    Matrix hf,hg,real,bracket;
    V dc;
};
struct Hess {
    vector<Block> a;
    vector<int> active;
    V df{},dg{},minuslap{};
    double t=0;
    explicit Hess(int m):a(m){}
    Block& get(int k){
        if(!a[k].used){a[k].used=true;active.push_back(k);}
        return a[k];
    }
    void clear(){
        for(int e:active)a[e]={};
        active.clear(); df={};dg={};minuslap={};t=0;
    }
    // Word coefficient c*t+d*t^2. Frames are those of the oriented
    // occurrences, hence the same routine also covers repeated links.
    void add(const Loop& o,const Field& u,int root,double cf,double df2,
             double cg,double dg2,bool face){
        array<Q,maxlen> h;
        Q p=o.frames(u,h);
        V y=imag(p);
        for(int i=0;i<o.n;++i)if(o.edge(i)==root){
            double si=o.inv(i)?-1:1;
            V di=act(h[i].adj(),y)*(-si);
            df=df+di*(cf+2*df2*p.a);
            dg=dg+di*(cg+2*dg2*p.a);
            minuslap=minuslap+di*(o.n*(3*cg+16*dg2*p.a));
            if(face)t+=p.a/6.;
            for(int j=0;j<o.n;++j){
                int e=o.edge(j);
                Block& z=get(e);
                double sj=o.inv(j)?-1:1;
                V dj=act(h[j].adj(),y)*(-sj);
                if(face)z.dc=z.dc+dj*(1./6.);
                for(int k=0;k<3;++k){
                    V aj=act(h[j],axes[k])*sj;
                    V rr=act(h[i].adj(),aj)*(-si*p.a);
                    V jj=act(h[i].adj(),y.cross(aj))*(si*((j>i)-(j<i)));
                    V m=rr+jj;
                    V outer=di*(2*dj.dot(axes[k]));
                    z.hf.add(k,m*(cf+2*df2*p.a)+outer*df2);
                    z.hg.add(k,m*(cg+2*dg2*p.a)+outer*dg2);
                    if(face){
                        z.real.add(k,rr*(-1.));
                        z.bracket.add(k,jj*(-1.));
                    }
                }
            }
        }
    }
};
struct Control {
    vector<Loop> extra;
    vector<vector<int>> inc;
    static array<int,4> start(const Loop& o,int root){
        int i=0;while(o.edge(i)!=root)++i;
        array<int,4> a;
        for(int k=0;k<4;++k)a[k]=o.inv(i)?-o.path[(i-k+4)%4]:o.path[(i+k)%4];
        return a;
    }
    explicit Control(const Basis& b):inc(b.M){
        // For each unordered pair of faces at e, cyclically orient both
        // from the positive edge. -2 grad t_p dot grad t_q is the trace
        // of P Q minus that of P Q^{-1}, in half-trace convention.
        for(int e=0;e<b.M;++e){
            vector<array<int,4>> ps;
            for(int k:b.incident[e])if(b.loops[k].plaquette())
                ps.push_back(start(b.loops[k],e));
            if(ps.size()!=6)throw std::runtime_error("incident faces");
            for(int j=0;j<6;++j)for(int k=0;k<j;++k)for(int s:{1,-1}){
                Loop o;o.n=8;o.j=s;
                for(int i=0;i<4;++i){
                    o.path[i]=ps[j][i];
                    o.path[i+4]=s>0?ps[k][i]:-ps[k][3-i];
                }
                if(s<0){ // remove the cyclic inverse pair
                    o.n=6;
                    for(int i=0;i<6;++i)o.path[i]=o.path[i+1];
                }
                for(int i=0;i<o.n;++i)if(i!=4||s<0)
                    inc[o.edge(i)].push_back(int(extra.size()));
                extra.push_back(o);
            }
        }
    }
};
struct Trial {Row c,g;};
void ritz_row(const Basis& b,const Field& u,int e,const Trial& z,Hess& h){
    h.clear();
    for(int idx:b.incident[e]){
        auto& o=b.loops[idx];int k=o.j;
        bool p=o.plaquette();
        h.add(o,u,e,z.c[k]*b.scale[k],p?z.c[k+1]*b.scale[k+1]:0,
              z.g[k]*b.scale[k],p?z.g[k+1]*b.scale[k+1]:0,p);
    }
}
void control_row(const Basis& b,const Control& ctr,const Field& u,
                 int e,double beta,Hess& h){
    h.clear();
    double m=1/std::sqrt(6.*b.N);
    for(int idx:b.incident[e]){
        auto& o=b.loops[idx];
        if(o.plaquette())h.add(o,u,e,12*m/beta,4*m,m,0,true);
    }
    for(int idx:ctr.inc[e]){
        auto& o=ctr.extra[idx];
        h.add(o,u,e,m*o.j,0,0,0,false);
    }
}
inline std::pair<double,double> cutoff(double t){
    // Smoothstep from zero to one in the mean of six plaquettes.
    if(t<=.35)return {0,0};
    if(t>=.85)return {1,0};
    double v=(t-.35)*2;
    return {v*v*(3-2*v),12*v*(1-v)};
}
int dist2(const Basis& b,int e,int k){
    int d2=0;
    for(int i=0;i<4;++i){
        int n=std::abs(b.coord(e/4,i)-b.coord(k/4,i));
        n=std::min(n,b.L-n);d2+=n*n;
    }
    return d2;
}
using Ledger=array<double,10>;
void tally(const Basis& b,int e,double beta,const Hess& h,const vector<V>& gradg,
           const vector<V>& force,Ledger& total){
    auto [chi,dchi]=cutoff(h.t);
    double a=0,ad=0,moment=0;
    V real{},br{},strong=h.minuslap*(1./beta);
    for(int k:h.active){
        auto& z=h.a[k];
        a+=z.hf.dot(z.hg);
        ad+=h.df.dot(z.hg.apply(z.dc));
        real=real+z.real.apply(gradg[k]);br=br+z.bracket.apply(gradg[k]);
        strong=strong+z.hg.apply(force[k]);
        int ds=dist2(b,e,k);
        for(int j=0;j<3;++j){
            V dw=z.hf.col[j]*chi+h.df*(z.dc.dot(axes[j])*dchi);
            moment+=ds*dw.dot(dw);
        }
    }
    strong=strong+real+br;
    if((h.dg-gradg[e]).dot(h.dg-gradg[e])>1e-21)
        throw std::runtime_error("gradient accumulation");
    // Z_* cancels. Unscaled stored values must be divided by Var(f).
    Ledger q{a*chi/beta,ad*dchi/beta,2*chi*h.df.dot(h.dg)/beta,
             chi*h.df.dot(real),chi*h.df.dot(br),chi*h.df.dot(h.df),
             chi*h.df.dot(strong),h.df.dot(h.df),moment/beta,
             (strong-h.df).dot(strong-h.df)};
    for(int j=0;j<int(total.size());++j)total[j]+=q[j];
}
struct Summary {
    Ledger ritz{},control{};
    double sum=0,sq=0;
    int n=0;
    static constexpr int roots=48,ctrlroots=16;
    void add(const Basis& b,const Control& ctr,const Field& u,const Trial& z,
             double beta,Random& rng,Hess& h,Grad& der){
        ++n;
        auto f=b.read(u,&der);
        vector<V> gg(b.M),force(b.M),gcontrol(b.M);
        double t=0;
        for(int k=0;k<b.M;++k){
            gg[k]=combine(der[k],z.g);
            force[k]=(der[k][0]+der[k][half])*(-1./b.scale[0]);
            gcontrol[k]=force[k]*(-1./std::sqrt(6.*b.N));
            t+=force[k].dot(gcontrol[k]);
        }
        t+=12/beta*(f[0]+f[half])/std::sqrt(2.);
        sum+=t;sq+=t*t;
        for(int j=0;j<roots;++j){
            // Stratify root orientation. Each site is uniform with replacement.
            int e=4*int(b.N*rng.unif())+j%4;
            ritz_row(b,u,e,z,h);
            tally(b,e,beta,h,gg,force,ritz);
            if(j<ctrlroots){
                control_row(b,ctr,u,e,beta,h);
                tally(b,e,beta,h,gcontrol,force,control);
            }
        }
    }
    std::string write(int box,int id,int M)const{
        std::ostringstream s;
        s<<std::setprecision(14)<<box<<','<<id<<','<<n<<','<<sum/n<<','<<sq/n;
        for(double a:ritz)s<<','<<a*M/(n*roots);
        for(double a:control)s<<','<<a*M/(n*ctrlroots);
        return s.str()+"\n";
    }
};
#ifndef DIRAC_TEST
int main(){
    Basis small(6),large(8);
    Control cs(small),cl(large);
    Trial z[4];
    for(auto& x:z)for(auto* v:{&x.c,&x.g})for(double& y:*v)
        if(!(std::cin>>y))throw std::runtime_error("expected 4 trial vectors");
    #pragma omp parallel for ordered schedule(dynamic,1)
    for(int j=2*chains;j<4*chains;++j){
        int box=j%4,id=j/4;
        auto& b=box<2?small:large;
        auto& ctr=box<2?cs:cl;
        Random r(2913771115ULL+1000003ULL*box+1009ULL*id);
        Summary s;
        Hess h(b.M);Grad grad;
        replay(b,box,id,[&](auto& u){s.add(b,ctr,u,z[box],betas[box%2],r,h,grad);});
        #pragma omp ordered
        std::cout<<s.write(box,id,b.M)<<std::flush;
    }
}
#endif
