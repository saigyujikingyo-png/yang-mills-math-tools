#define DIRAC_TEST
#include "ledger.cpp"
static double absmax=0;
static void check(double x,double tol){
    if(!(std::abs(x)<=tol)){
        std::cerr<<"discrepancy "<<x<<" vs tolerance "<<tol<<"\n";
        throw std::runtime_error("derivative or symmetry mismatch");
    }
    absmax=std::max(absmax,std::abs(x));
}
static Q rot(V v,double t){
    return Q{std::cos(t),0,0,0}+pure(v)*std::sin(t);
}
static double local(const Basis& b,const Field& u,int root,const Row& c){
    double a=0;
    for(int idx:b.incident[root]){
        auto& o=b.loops[idx];
        double t=o.trace(u);
        a+=c[o.j]*b.scale[o.j]*t;
        if(o.plaquette())a+=c[o.j+1]*b.scale[o.j+1]*t*t;
    }
    return a;
}
// Independent expression for grad H0(sum t_p). Uses the negative force
// and Hessian of S obtained directly from the six three-link staples.
static V force_at(const Basis& b,const Field& u,int e){
    return imag(u[e]*b.staple(u,e).adj());
}
static V ctrl_gradient(const Basis& b,const Field& u,int root,double beta){
    Q a=u[root]*b.staple(u,root).adj();
    V dir=imag(a),v=dir*a.a;
    Field w=u;
    for(int idx:b.incident[root]){
        auto& o=b.loops[idx];if(!o.plaquette())continue;
        for(int i=0;i<4;++i){
            int k=o.edge(i);if(k==root)continue;
            V f=force_at(b,u,k);
            Q p=u[k];
            // d/dt exp(t f) at zero is the pure quaternion f.
            w[k]=pure(f)*p;
            Q plus=b.staple(w,root);
            w[k]=pure(f)*p*(-1.);
            Q minus=b.staple(w,root);
            w[k]=p;
            v=v+imag(u[root]*(plus-minus).adj())*.5;
        }
    }
    return (dir*(-12./beta)-v*2.)*(1./std::sqrt(6.*b.N));
}
static void test(int L){
    Basis b(L);Control ctr(b);
    Field u(b.M),v(b.M),w(b.M);
    Random r(326711+L);
    for(auto& q:u)q=r.haar();
    double beta=betas[1];
    for(int i=0;i<6;++i)b.sweep(u,r,beta);
    Field gauge(b.N);for(auto& q:gauge)q=r.haar();
    for(int i=0;i<b.M;++i){
        int x=i/4,k=i%4;
        v[i]=gauge[x]*u[i]*gauge[b.shift(x,k)].adj();
        w[i]=u[4*b.shift(x,0)+k];
        check(1.-u[i].norm(),1e-12);
    }
    Grad grad;
    Row obs{},obsg{};
    auto fi=b.read(u,&grad,nullptr,&obs);
    auto fg=b.read(v,nullptr,nullptr,&obsg),ft=b.read(w);
    for(int k=0;k<d;++k){
        check(fi[k]-fg[k],1e-10);check(fi[k]-ft[k],1e-10);
        check(obs[k]-obsg[k],1e-10);
    }
    w=u;b.refresh(w,r,beta);
    for(int e=0;e<b.M;++e)if(b.wall(e))check((u[e]-w[e]).norm(),0.);
    Trial z{};for(double& a:z.c)a=r.unif()-.5;
    for(double& a:z.g)a=r.unif()-.5;
    Hess h(b.M),ctl(b.M),temp(b.M);
    const double dt=1e-5;
    int active=0;
    for(int j=0;j<15;++j){
        int e=int(r.unif()*b.M);
        ritz_row(b,u,e,z,h);
        control_row(b,ctr,u,e,beta,ctl);
        check((ctl.df-ctrl_gradient(b,u,e,beta)).dot(ctl.df-ctrl_gradient(b,u,e,beta)),1e-21);
        int g=e;
        for(int id:b.incident[e])if(b.loops[id].plaquette()){
            for(int i=0;i<4;++i)if(b.loops[id].edge(i)!=e){
                g=b.loops[id].edge(i);break;
            }
            break;
        }
        for(int k:{e,g}){
            auto& block=h.a[k];
            for(V dir:axes){
                w=u;v=u;
                w[k]=rot(dir,dt)*w[k];
                v[k]=rot(dir,-dt)*v[k];
                auto diff=[&](V x,V y){
                    if(k==e){
                        x=act(rot(dir,-dt/2),x);y=act(rot(dir,dt/2),y);
                    }
                    return (x-y)*(.5/dt);
                };
                V measured=diff(force_at(b,w,e),force_at(b,v,e));
                V expected=block.real.apply(dir)+block.bracket.apply(dir);
                auto error=measured-expected;
                check(std::sqrt(error.dot(error)),2e-8);
                V hcontrol=diff(ctrl_gradient(b,w,e,beta),ctrl_gradient(b,v,e,beta));
                error=hcontrol-ctl.a[k].hf.apply(dir);
                check(std::sqrt(error.dot(error)),2e-8);
                ritz_row(b,w,e,z,temp);
                V dfp=temp.df;double chip=cutoff(temp.t).first;
                ritz_row(b,v,e,z,temp);
                V dfm=temp.df;double chim=cutoff(temp.t).first;
                error=diff(dfp,dfm)-block.hf.apply(dir);
                check(std::sqrt(error.dot(error)),2e-8);
                auto [chi,der]=cutoff(h.t);
                if(chi>0 && chi<1)++active;
                check((chip-chim)*.5/dt-der*block.dc.dot(dir),2e-8);
                if(k==e){
                    check(.5/dt*(local(b,w,e,z.c)-local(b,v,e,z.c))-h.df.dot(dir),1e-8);
                    check((combine(grad[e],z.c)-h.df).dot(dir),1e-12);
                }
            }
        }
    }
    if(!active) throw std::runtime_error("cutoff derivative never exercised");
}
int main(){
    test(6);test(8);
    std::cout<<"gauge translation walls dchi mixed_Hess J control max="<<absmax<<"\n";
}
