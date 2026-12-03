// Separate link substitutions and exact temporal reflection on a deterministic field.
#include "z2-frozen-engine.hpp"

int main() {
    constexpr int side=4,period=28,t=12;
    Geometry g(side);
    Lattice box(side,period,true);
    Random rng(35189456341ULL);
    Field f=box.initialize(rng,true);
    for(int i=0;i<5;i++) box.sweep(f,beta,rng);
    Level center=g.level(f,t,period,&box);
    Three manual{};
    double worst=0.;
    auto change=[&](int edge,Q u){
        auto save=f[edge];
        f[edge]=u;
        auto plus=g.level(f,t,period).word;
        for(auto& x:u)x=-x;
        f[edge]=u;
        auto minus=g.level(f,t,period).word;
        f[edge]=save;
        for(int i=0;i<3;i++)plus[i]=(plus[i]-minus[i])/2;
        return plus;
    };
    for(int i:g.color) {
        int edge=4*(t*g.v+i)+1;
        auto orig=f[edge],h=box.edge_staple(f,edge);
        auto val=change(edge,orig);
        for(int j=0;j<3;j++) manual[j]+=3*val[j];
        for(int k=1;k<4;k++) {
            Q e{};e[k]=1;
            Q tangent=mul(orig,e);
            auto grad=change(edge,tangent);
            for(int j=0;j<3;j++) manual[j]-=beta*dot(tangent,h)*grad[j];
        }
    }
    for(int j=0;j<3;j++) worst=std::max(worst,std::abs(manual[j]-center.s0[j]-center.sm[j]-center.sp[j]));
    Field reversed(f.size());
    for(int i=0;i<period;i++)for(int s=0;s<g.v;s++){
        int k=4*(i*g.v+s), back=4*(((period-i)%period)*g.v+s);
        reversed[k]=inverse(f[4*(((2*period-i-1)%period)*g.v+s)]);
        for(int j=1;j<4;j++) reversed[k+j]=f[back+j];
    }
    std::vector<Level> forward(period),backward(period);
    for(int i=0;i<period;i++){
        forward[i]=g.level(f,i,period,&box);
        backward[i]=g.level(reversed,i,period,&box);
    }
    double reflect=0.,reads_error=0.;
    for(int i=0;i<period;i++){
        auto a=g.reads(forward,i,-1),b=g.reads(backward,(period-i)%period,1);
        for(int j=0;j<7;j++)reads_error=std::max(reads_error,std::abs(a[j]-b[j]));
        for(int j=0;j<3;j++)reflect=std::max(reflect,std::abs(forward[i].sm[j]-backward[(period-i)%period].sp[j]));
    }
    std::cout<<std::setprecision(12)<<"score "<<worst<<" score reflection "<<reflect<<" wave reflection "<<reads_error<<std::endl;
    for(int j=0;j<3;j++)std::cout<<manual[j]<<' '<<center.s0[j]+center.sp[j]+center.sm[j]<<" | ";
    std::cout<<std::endl;
    if(worst>5e-12||reflect>5e-12||reads_error>5e-12)return 1;
}
