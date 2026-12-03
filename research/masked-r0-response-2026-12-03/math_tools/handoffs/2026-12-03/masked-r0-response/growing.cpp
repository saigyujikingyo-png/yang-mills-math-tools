// Single-link polynomial score family for the separately frozen r1 follow-up.
#include "frozen-geometry.hpp"
namespace {
constexpr int degrees=5, grams=degrees*(degrees+1)/2;
struct RLayer {
    Level words;
    Arr<degrees> past{},future{};
    Arr<grams> cost{};
};
struct RGeometry {
    Geometry g;
    Lattice box;
    std::vector<int> down;
    explicit RGeometry(int side):g(side),box(side,nt,true),down(g.v){
        for(int i=0;i<g.v;i++)down[g.right[i][2]]=i;
    }
    RLayer measure(const Field& f,int t)const{
        RLayer r;
        r.words=g.level(f,t,nt);
        int b=g.v*t,l=g.v*((t+nt-1)%nt),a=g.v*((t+1)%nt);
        for(int mu=1;mu<=2;mu++)for(int i=0;i<g.v;i++){
            int ix=g.right[i][mu-1],up=g.right[i][2],below=down[i],sideBelow=g.right[below][mu-1];
            Q grad=mul(mul(f[4*(b+i)+3],f[4*(b+up)+mu]),inverse(f[4*(b+ix)+3]));
            addq(grad,mul(mul(inverse(f[4*(b+below)+3]),f[4*(b+below)+mu]),f[4*(b+sideBelow)+3]));
            const Q& u=f[4*(b+i)+mu];
            double p=dot(u,grad), n2=std::max(0.,dot(grad,grad)-p*p);
            Q hp=mul(mul(f[4*(b+i)],f[4*(a+i)+mu]),inverse(f[4*(b+ix)]));
            Q hm=mul(mul(inverse(f[4*(l+i)]),f[4*(l+i)+mu]),f[4*(l+ix)]);
            Q h=box.edge_staple(f,4*(b+i)+mu);
            auto force=[&](const Q& k){return beta*(p*dot(u,k)-dot(grad,k));};
            double total=3*p+force(h), time=force(hm)-force(hp);
            double monomial=1.,last=0.;
            double sign=mu==1?1.:-1.;
            Arr<degrees> score{};
            for(int k=0;k<degrees;k++){
                double full=(monomial*total-.5*k*last*n2)/g.root;
                double sided=monomial*time/g.root;
                score[k]=full;
                r.past[k]+=sign*(full+sided)/4;
                r.future[k]+=sign*(full-sided)/4;
                last=monomial;monomial*=p*.5;
            }
            int pos=0;
            for(int j=0;j<degrees;j++)for(int k=j;k<degrees;k++)r.cost[pos++]+=.25*score[j]*score[k];
        }
        return r;
    }
    Arr<degrees+grams> frame(const Field& f)const{
        std::vector<RLayer> row;
        row.reserve(nt);
        for(int t=0;t<nt;t++)row.push_back(measure(f,t));
        Arr<degrees+grams> out{};
        for(int t=0;t<nt;t++){
            auto at=[&](int j)->const RLayer&{return row[(nt+t+j)%nt];};
            auto F=[&](int j){return at(j).words.el-at(j+1).words.el+
                .5*(at(j).words.word[0]-at(j+2).words.word[0]);};
            auto J=[&](int j){return (at(j).words.word[0]+at(j).words.word[1])/64;};
            double future=F(8)-J(4),past=-F(-10)-J(-4);
            for(int k=0;k<degrees;k++)
                out[k]+=.5*(future*at(0).past[k]+past*at(0).future[k])/nt;
            for(int j=0;j<grams;j++)out[degrees+j]+=at(0).cost[j]/nt;
        }
        return out;
    }
};
}
#ifndef YM_GROW_FIXTURE
int main(int argc,char** argv){
    if(argc!=4)throw std::invalid_argument("growing train|keep L index");
    bool keep=std::string(argv[1])=="keep";
    if(!keep && std::string(argv[1])!="train")throw std::invalid_argument("split");
    int side=std::stoi(argv[2]),index=std::stoi(argv[3]);
    if((side!=4&&side!=6)||index<0||index>=(keep?96:32))throw std::invalid_argument("frozen job");
    Random rng((keep?283477727111917ULL:92716648372617ULL)+1000000007ULL*side+1000003ULL*index);
    RGeometry geom(side);
    Field f=geom.box.initialize(rng,index%2);
    for(int j=0;j<320;j++)geom.box.sweep(f,beta,rng);
    std::cout<<std::setprecision(17);
    for(int i=0;i<96;i++){
        for(int j=0;j<5;j++)geom.box.sweep(f,beta,rng);
        auto v=geom.frame(f);std::cout<<index<<','<<i;
        for(double x:v)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
#endif
