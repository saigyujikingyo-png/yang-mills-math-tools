// Full ordinary roots, one pinned opposite slice, and the six-face law of a closing link.
#include "ym_reflected_seams_core.hpp"
#include <fstream>
#include <iomanip>

namespace spatial_pin {
using reflected::Field;
constexpr int L=12, m=6, V=L*L*L;
constexpr double beta=reflected::beta;

int move(int q,int mu,int sign,int l,int tperiod) {
    const int stride=mu==0?l*l*l:mu==1?1:mu==2?l:l*l;
    const int n=mu==0?tperiod:l, x=q/stride%n;
    return q+stride*((x+n+sign)%n-x);
}

Q transporter(const Field& u,int q,int mu,int nu,int sign,int l,int tperiod) {
    auto e=[&](int p,int d){return u[4*p+d];};
    int qmu=move(q,mu,1,l,tperiod);
    if (sign>0) return mul(mul(e(q,nu),e(move(q,nu,1,l,tperiod),mu)),
                           inverse(e(qmu,nu)));
    int qm=move(q,nu,-1,l,tperiod);
    return mul(mul(inverse(e(qm,nu)),e(qm,mu)),e(move(qm,mu,1,l,tperiod),nu));
}

struct Pin {Q h, aligned; double r;};

Pin pin(const Field& u,int q,int mu,int face,int l,int tperiod) {
    Q h{};
    for(int d=0;d<4;++d) if(d!=mu) for(int sign:{-1,1}) {
        auto s=transporter(u,q,mu,d,sign,l,tperiod);
        for(int a=0;a<4;++a) h[a]+=beta*s[a];
    }
    auto t=transporter(u,q,mu,face,1,l,tperiod);
    return {h,mul(h,inverse(t)),std::sqrt(dot(h,h))};
}

Field ordinary(const Field& full,int copy) {
    Field y(4*m*V);
    for(int t=0;t<m;++t) for(int x=0;x<V;++x) {
        int p=m*copy+t, g=2*t+2*(t>2)+copy;
        y[4*(t*V+x)]=full[(36+g)*V+x];
        for(int d=0;d<3;++d)y[4*(t*V+x)+1+d]=full[3*(p*V+x)+d];
    }
    return y;
}

Field replay(int id,const std::string& archive) {
    const auto seed=982036400380013ULL+909175417ULL*id;
    Random init(seed+318283),anchor(seed+8204737);
    reflected::ArmRng a(seed+26001157),b(seed+55001627);
    std::array<reflected::ArmRng*,2> arms{&a,&b};
    reflected::CirclePair circle(L,0.,0.);
    reflected::SpinMean base(beta),zero(0.);
    Field field=circle.initialize(init,id%2);
    for(int k=0;k<(id%4<2?512:896);++k)circle.sweep(field,anchor,arms,base,zero);
    std::ifstream input(archive,std::ios::binary);
    Field z(12*V);
    if(!input.read(reinterpret_cast<char*>(z.data()),sizeof(Q)*z.size()))
        throw std::runtime_error("missing original root");
    for(int c=0;c<2;++c) for(int a0=0;a0<2;++a0) {
        int p=6*c+(a0?4:1),w=2*c+a0;
        if(!std::equal(z.begin()+w*3*V,z.begin()+(w+1)*3*V,field.begin()+p*3*V))
            throw std::runtime_error("original four-slice binary mismatch");
    }
    double action_sum=0;
    for(int c=0;c<2;++c) {
        Slab single(L,m,0,init,false,true);
        single.restore_snapshot(ordinary(field,c));
        action_sum+=single.action();
    }
    auto parts=circle.actions(field);
    const double native=72.*V-(parts[0]+parts[1]+parts[2]+parts[5]+parts[6]);
    if(std::abs(native-action_sum)>2e-7) throw std::runtime_error("ordinary circle conversion mismatch");
    return field;
}

void run(int id,const std::string& archive) {
    const auto original=replay(id,archive);
    std::cout<<std::setprecision(17)<<"root,copy,draw,face,h0,rho\n";
    for(int c=0;c<2;++c) {
        Random inner(1085229706447529ULL+1189470391ULL*id+207401899ULL*c);
        Slab box(L,m,0.,inner,false,true);
        box.restore_snapshot(ordinary(original,c));
        const auto first=box.snapshot();
        for(int n=0;n<64;++n) {
            if(n) for(int k=0;k<2;++k)box.sweep(beta,inner,1,6);
            auto field=box.snapshot();
            for(int x=0;x<V;++x)for(int d=1;d<4;++d)
                if(field[4*(V+x)+d]!=first[4*(V+x)+d])throw std::runtime_error("X changed");
            int idface=0;
            for(int z:{0,6})for(int y:{0,6})for(int x:{0,6}) {
                int q=4*V+x+L*(y+L*z);
                for(int mu=1;mu<4;++mu)for(int nu=mu+1;nu<4;++nu) {
                    auto p=pin(field,q,mu,nu,L,m);
                    std::cout<<id<<','<<c<<','<<n<<','<<idface++<<','
                             <<p.aligned[0]<<','<<p.r<<'\n';
                }
            }
        }
    }
}

void check() {
    const int l=4,tperiod=6, volume=l*l*l;
    Random rng(9696743043221ULL);
    Slab box(l,tperiod,0.,rng,true,true);
    auto f=box.snapshot(),g=f;
    std::vector<Q> gauge(volume*tperiod);
    for(auto& u:gauge)u=rng.haar();
    for(int q=0;q<volume*tperiod;++q)for(int mu=0;mu<4;++mu)
        g[4*q+mu]=mul(mul(gauge[q],f[4*q+mu]),inverse(gauge[move(q,mu,1,l,tperiod)]));
    double err=0;
    for(int q:{9,76,135,280})for(int mu=1;mu<4;++mu) {
        const int nu=(mu==1?2:1);
        const auto a=pin(f,q,mu,nu,l,tperiod),b=pin(g,q,mu,nu,l,tperiod);
        err=std::max({err,std::abs(a.r-b.r),std::abs(a.aligned[0]-b.aligned[0])});
        Q fresh=rng.haar();
        box.restore_snapshot(f);double old=box.action();
        auto trial=f;trial[4*q+mu]=fresh;
        box.restore_snapshot(trial);
        double expected=dot(f[4*q+mu],a.h)-dot(fresh,a.h);
        err=std::max(err,std::abs(beta*(box.action()-old)-expected));
    }
    if(err>1e-10)throw std::runtime_error("gauge transformation or six-face finite difference failed");
    std::cout<<"orbit and all six face derivatives validated, max error "<<err<<'\n';
}
}
int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="check"){spatial_pin::check();return 0;}
    if(argc!=3)throw std::invalid_argument("check | root-id original.f64");
    const int i=std::stoi(argv[1]);
    if(i<0||i>=24)throw std::invalid_argument("root");
    spatial_pin::run(i,argv[2]);
}
