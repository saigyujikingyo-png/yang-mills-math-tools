// Negative hidden-label product on a visible high-confidence endpoint pair.
#include <numeric>
#define YM_ODD_WILSON_LIBRARY
#include "mixed_odd_wilson.cpp"

namespace confidence {
constexpr std::array<double,4> cuts{.5,.8,1.1,1.5};
using Moments=std::array<double,15>;
double scale(int l){return l==3?.007131217863201432:.004505418971472698;}
int bin(double r){return std::upper_bound(cuts.begin(),cuts.end(),r)-cuts.begin();}

Moments measure(const odd::Reader& reader,const slice::Box& box,const slice::Fields& field,int l){
    Moments out{};
    size_t n=reader.walk(box,field,[&](int left,int right,double x,double y){
        double delta=x-y;int sprod=((x>0)-(x<0))*((y>0)-(y<0));int label=left*right;
        out[0]+=(left-right)*delta;out[1]+=delta*delta;out[2]+=label*(sprod-1);
        out[3]+=(sprod==0);out[4]+=label;
        if(sprod>=0)return;
        int k=bin(std::min(std::abs(x),std::abs(y))/scale(l));
        out[5+k]++;out[10+k]+=-2*label;
    });
    for(double& v:out)v/=n;
    return out;
}
void check(){
    if(bin(.49)!=0||bin(.5)!=1||bin(.8)!=2||bin(1.1)!=3||bin(1.5)!=4)
        throw std::logic_error("half-open intervals");
    Random rng(20359471002);double error=0;
    for(int l:{3,6})for(int c=0;c<3;++c){
        slice::Box box(l,l,l/3,c);smeared::SpatialAPE ape(l,l);odd::Reader reader(l,c);
        auto f=ape.apply(box.initial(rng,true),l==3?1:4);auto m=measure(reader,box,f,l);
        auto prior=reader.measure(box,f);
        double equal=0,opposite=0;
        auto n=reader.walk(box,f,[&](int a,int b,double x,double y){
            if(x*y<0){if(a==b)++equal;else ++opposite;}
        });
        auto check=[&](double a,double b){error=std::max(error,std::abs(a-b));};
        check(m[0],prior[0]);check(m[1],prior[1]);check(m[3],0.);
        check(std::accumulate(m.begin()+10,m.end(),0.),m[2]);
        check(m[2],2*(opposite-equal)/n);
        check(std::accumulate(m.begin()+5,m.begin()+10,0.),(opposite+equal)/n);
        for(int k=0;k<5;++k)if(std::abs(m[10+k])>2*m[5+k]+1e-14)throw std::logic_error("bound");
    }
    if(error>2e-12)throw std::logic_error("pair diagnostics or scale");
    std::cout<<"two physical boxes, three seams, interval boundaries and signed mismatch: "<<error<<"\n";
}
}
int main(int argc,char** argv){
    using namespace confidence;
    if(argc==2&&std::string(argv[1])=="--check"){check();return 0;}
    if(argc!=8)return 2;
    int l=std::stoi(argv[1]),c=std::stoi(argv[2]),warm=std::stoi(argv[3]),count=std::stoi(argv[4]),
        stride=std::stoi(argv[5]),block=std::stoi(argv[6]);auto seed=std::stoull(argv[7]);
    if((l!=3&&l!=6)||c<0||c>2||warm<0||count<1||stride<1||block<1||count%(stride*block))return 2;
    double beta=l==3?2.299188:2.510363;int steps=l==3?1:4;
    slice::Box box(l,l,l/3,c);smeared::SpatialAPE ape(l,l);odd::Reader reader(l,c);
    Random rng(seed);auto f=box.initial(rng,seed%2);Moments sum{};double plaq=0.;
    std::cout<<std::setprecision(15)<<"# L "<<l<<" seam "<<c<<" warm "<<warm<<" count "<<count<<" stride "<<stride
             <<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<" scale "<<scale(l)<<" beta "<<beta
             <<"\n# sweep plaquette old_m old_M old_C tie J p0 p1 p2 p3 p4 z0 z1 z2 z3 z4\n";
    for(int it=1;it<=warm+count;++it){
        box.sweep(f,beta,rng);int t=it-warm;if(t<=0||t%stride)continue;
        auto m=measure(reader,box,ape.apply(f,steps),l);for(size_t j=0;j<m.size();++j)sum[j]+=m[j];
        plaq+=box.action(f)/(6.*l*l*l*l);
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<plaq/block;plaq=0.;for(auto& v:sum){std::cout<<' '<<v/block;v=0.;}std::cout<<'\n';
    }
}
