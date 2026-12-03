#include "z2-frozen-engine.hpp"
#include "extra.hpp"
int main() {
    constexpr int period=28,t=12;
    std::cout<<std::setprecision(17);
    for(int l: {4,6}) {
        Geometry g(l);
        Lattice box(l,period,true);
        Random rng(309619+t+l);
        Field f=box.initialize(rng,true);
        for(int j=0;j<4;++j)box.sweep(f,beta,rng);
        auto show=[](const auto& x){for(auto s:x)std::cout<<s<<' ';};
        for(int j=t-1;j<=t+1;++j)for(int i=0;i<g.v;++i)
            for(int k=0;k<4;++k)show(f[4*(j*g.v+i)+k]);
        auto a=g.level(f,t,period,&box);
        show(a.s0);show(a.sm);show(a.sp);
        show(Extra::integrated(g,box,f,t,period));
        Field reflected(f.size());
        for(int j=0;j<period;++j)for(int i=0;i<g.v;++i){
            int r=4*(j*g.v+i),s=4*(((period-j)%period)*g.v+i);
            reflected[r]=inverse(f[4*(((2*period-j-1)%period)*g.v+i)]);
            for(int k=1;k<4;++k)reflected[r+k]=f[s+k];
        }
        show(Extra::integrated(g,box,reflected,period-t,period));
        std::vector<Level> aa(period);
        for(int j=0;j<period;++j)aa[j]=g.level(f,j,period,&box);
        for(auto& x:aa){show(x.word);std::cout<<x.el<<' ';show(x.sm);show(x.sp);}
        Extra e(period);
        for(int j=0;j<period;++j) {
            auto left=g.reads(aa,j,-1),right=g.reads(aa,j,1);
            e.read(g,box,f,aa,j,left,right);
        }
        std::cout<<0;e.show();std::cout<<'\n';
    }
}
