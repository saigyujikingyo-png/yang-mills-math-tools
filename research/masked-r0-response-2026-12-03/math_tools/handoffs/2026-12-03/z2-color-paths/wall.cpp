// True Wilson column scores and their nearest-time cost, on matching physical boundaries.
#include "z2-frozen-engine.hpp"
int main(int argc,char** argv){
    if(argc!=3) throw std::invalid_argument("wall side chain");
    int side=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    if((side!=4&&side!=6)||chain<0||chain>=48) throw std::invalid_argument("frozen job");
    Geometry g(side);
    Lattice box(side,nt,true);
    Random rng(37415296139171ULL+1000000007ULL*side+1000003ULL*chain);
    Field f=box.initialize(rng,chain%2);
    for(int i=0;i<320;i++) box.sweep(f,beta,rng);
    std::vector<Level> o(nt);
    std::cout<<std::setprecision(17);
    for(int frame=0;frame<96;frame++){
        for(int i=0;i<5;i++) box.sweep(f,beta,rng);
        for(int t=0;t<nt;t++)o[t]=g.level(f,t,nt,&box);
        Arr<6> g0{},g1{};
        Arr<4> with4{};
        Arr<24> mixed{};
        Arr<3> ends{},nn{};
        for(int t=0;t<nt;t++){
            auto at=[&](int j)->const Level&{return o[(nt+t+j)%nt];};
            auto temporal=[&](int d,int k){
                int j=d>0?k:-k-2;
                return d*(at(j).el-at(j+1).el+(at(j).word[0]-at(j+2).word[0])/2);
            };
            auto wave=[&](int d)->Arr<8>{
                double J0=(at(0).word[0]+at(0).word[1])/64;
                double J4=(at(4*d).word[0]+at(4*d).word[1])/64;
                return {at(d).word[0],at(d).word[1],at(4*d).word[0],at(4*d).word[1],
                        temporal(d,4)-J0,temporal(d,8)-J4,temporal(d,9),temporal(d,5)-temporal(d,1)};
            };
            auto a=wave(-1),b=wave(1);
            Arr<2> x={a[6],a[7]},y={b[6],b[7]},am={a[2],a[3]},bm={b[2],b[3]},ep{};
            for(int i=0;i<2;i++)ep[i]=(am[i]+bm[i])/2;
            Three s{},n{},ls{},rs{};
            for(int j=0;j<3;j++){
                s[j]=at(0).s0[j]+at(0).sm[j]+at(0).sp[j];
                n[j]=at(1).s0[j]+at(1).sm[j]+at(1).sp[j];
                ls[j]=at(0).s0[j]+2*at(0).sm[j];
                rs[j]=at(0).s0[j]+2*at(0).sp[j];
            }
            gram(g0.data(),s,s,1./nt);gram(g1.data(),s,n,1./nt);
            outer(mixed.data(),a,rs,.5/nt);outer(mixed.data(),b,ls,.5/nt);
            gram(ends.data(),ep,ep,1./nt);
            gram(nn.data(),x,y,1./nt);
            outer(with4.data(),x,bm,.5/nt);outer(with4.data(),y,am,.5/nt);
        }
        std::cout<<chain<<','<<frame;
        auto emit=[](const auto& xx){for(double k:xx)std::cout<<','<<k;};
        emit(g0);emit(g1);emit(mixed);emit(ends);emit(nn);
        emit(with4);
        std::cout<<'\n';
    }
    return 0;
}
