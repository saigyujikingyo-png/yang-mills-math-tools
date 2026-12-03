// Retain the two complete spatial fields. Each temporal edge belongs to one arm.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "../../../../scalar/mixed_paired_free_arc_boundary.cpp"
namespace ten {
using boundary::Field;
constexpr int L=10,T=10,V=1000,M=5;
constexpr double beta=2.510363;
constexpr int stride[3]={1,L,L*L};
using Slice=std::array<std::array<double,V>,3>;
using Tape=std::array<Slice,T>;
int adv(int x,int k,int s){
    int d=stride[k];
    return x+d*((x/d%L+L+s)%L-x/d%L);
}
Slice shear(const Field& f,int t){
    Slice out{};
    for(int x=0;x<V;x++){
        auto face=[&](int i,int j){
            auto edge=[&](int y,int k){return f[4*(V*t+y)+1+k];};
            return dot(mul(edge(x,i),edge(adv(x,i,1),j)),mul(edge(x,j),edge(adv(x,j,1),i)));
        };
        double a=face(1,2),b=face(2,0),c=face(0,1);
        out[0][x]=(c-b)*.5;out[1][x]=(a-c)*.5;out[2][x]=(b-a)*.5;
    }
    return out;
}
std::array<double,10> moments(const Tape& f,int offset){
    std::array<double,10> u{};
    for(int n=1;n<=5;++n)for(int b:{offset,offset+M})for(int sign:{-1,1}){
        const Slice& l=f[(b-sign*(n/2)+T)%T];
        const Slice& r=f[(b+sign*(n-n/2)+T)%T];
        double a=0,d=0;
        for(int k=0;k<3;k++)for(int x=0;x<V;x++){
            int p=adv(x,k,1),m=adv(x,k,-1);
            a+=l[k][x]*r[k][x];
            d+=(l[k][p]-2*l[k][x]+l[k][m])*(r[k][p]-2*r[k][x]+r[k][m]);
        }
        u[n-1]+=a/(12*V);u[n+4]+=d/(72*V);
    }
    return u;
}
void run(int i,bool fixture){
    boundary::Lattice lat(L,T,true);
    auto seed=591347118130057ULL+1000003ULL*i;
    Random outer(seed),a(seed+70000000001ULL),b(seed+150000000019ULL);
    Field f=lat.initialize(outer,i%2);
    int warm=fixture?3:(i%2?1024:768), inner=fixture?3:64;
    for(int j=0;j<warm;j++)lat.sweep(f,beta,outer);
    std::cout<<std::setprecision(17);
    for(int n=0;n<(fixture?1:64);n++){
        for(int j=0;j<5;j++)lat.sweep(f,beta,outer);
        int offset=(i+n)%M;
        Field w=f;
        Tape raw{},avg{};
        auto dump=[&](){if(fixture)std::cout.write(reinterpret_cast<const char*>(w.data()),w.size()*sizeof(Q));};
        dump();
        for(int t=0;t<T;t++){
            raw[t]=shear(w,t);
            if(t%M==offset)avg[t]=raw[t];
        }
        for(int step=0;step<inner;++step){
            for(int t=0;t<T;t++){
                int r=(t+T-offset)%T;
                Random& gen=r<M?a:b;
                for(int x=t*V;x<(t+1)*V;x++)for(int k=0;k<4;k++)
                    if(!k||r%M)lat.update_edge(w,4*x+k,beta,gen);
            }
            dump();
            for(int t=0;t<T;t++)if(t%M!=offset){
                auto y=shear(w,t);
                for(int k=0;k<3;k++)for(int x=0;x<V;x++)avg[t][k][x]+=y[k][x]/inner;
            }
        }
        if(!fixture)std::cout<<i<<','<<n;
        for(const auto* tape:{&raw,&avg}){
            auto v=moments(*tape,offset);
            if(fixture)std::cout.write(reinterpret_cast<const char*>(v.data()),sizeof(v));
            else for(double a:v)std::cout<<','<<a;
        }
        if(!fixture)std::cout<<'\n';
    }
}
}
int main(int argc,char** argv){
    if(argc!=3)return 1;
    ten::run(std::stoi(argv[1]),std::stoi(argv[2])!=0);
}
