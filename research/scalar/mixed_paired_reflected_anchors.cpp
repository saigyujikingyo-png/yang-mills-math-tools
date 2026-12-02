// Read magnetic plaquettes on the four existing reflection slices. No new updates.
#include "ym_reflected_seams_core.hpp"
#include <chrono>

namespace anchor_magnetic {
using reflected::Field;
using reflected::CirclePair;
using reflected::ArmRng;
using reflected::SpinMean;
constexpr int period=6;

int site_plus(int x,int i,int l){
    int stride=i==0?1:(i==1?l:l*l);
    return x+stride*((x/stride)%l==l-1?1-l:1);
}

std::array<double,4> magnetic(const Field& field,int l){
    std::array<double,4> averages{};
    int v=l*l*l;
    for(int k=0;k<4;++k){
        int plane=period*(k/2)+(k%2==0?1:4);
        auto link=[&](int x,int i)->const Q&{return field[3*(plane*v+x)+i];};
        double sum=0;
        for(int x=0;x<v;++x)for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
            Q up=mul(link(x,i),link(site_plus(x,i,l),j));
            Q down=mul(link(x,j),link(site_plus(x,j,l),i));
            sum+=dot(up,down);
        }
        averages[k]=sum/(3*v);
    }
    return averages;
}

void check(){
    const int l=4,v=l*l*l;
    CirclePair(l,0,0).check();
    CirclePair(l,.5,.5).check();
    CirclePair box(l,.5,.5);
    Random rng(1083349957559ULL);
    Field cold=box.initialize(rng,false);
    for(int k=0;k<4;++k){
        int p=period*(k/2)+(k%2?4:1);
        int e=3*(p*v+13)+1;
        cold[e][0]=-1;
        auto test=magnetic(cold,l);
        for(int j=0;j<4;++j)
            if(std::abs(test[j]-(1-(j==k?8.:0.)/(3*v)))>1e-12)
                throw std::logic_error("incorrect anchor or plaquette multiplicity");
        cold[e]=identity;
    }
    auto field=box.initialize(rng,true),changed=field;
    std::vector<Q> vg(2*period*v);
    for(auto& q:vg)q=rng.haar();
    for(int p=0;p<2*period;++p)for(int x=0;x<v;++x)for(int i=0;i<3;++i){
        int e=3*(p*v+x)+i;
        changed[e]=mul(mul(vg[p*v+x],field[e]),inverse(vg[p*v+site_plus(x,i,l)]));
    }
    auto before=magnetic(field,l),after=magnetic(changed,l);
    for(int j=0;j<4;++j)if(std::abs(before[j]-after[j])>1e-13)
        throw std::logic_error("anchor gauge covariance failure");
    std::cout<<"four anchor indices, face multiplicities and independent vertex gauges passed\n";
}

void run(bool bench,int stratum,int id,int warm,int count,int stride){
    if((stratum!=0&&stratum!=1)||id<0||id>=12||warm<0||count<1||stride<1)
        throw std::invalid_argument("stratum, chain, warm, records or stride");
    constexpr int l=12;
    double s=stratum*.5;
    std::uint64_t seed=18910233844733ULL+stratum*736249845181ULL+id*412308527ULL;
    Random initial(seed+72613),anchor(seed+3894417);
    ArmRng a(seed+3215743991ULL),b(seed+7080522887ULL);
    std::array<ArmRng*,2> arms{&a,&b};
    CirclePair box(l,s,s);
    SpinMean diagonal(reflected::beta*(1-s)),cross(reflected::beta*s);
    Field field=box.initialize(initial,id%2);
    auto start=std::chrono::steady_clock::now();
    for(int j=0;j<warm;++j)box.sweep(field,anchor,arms,diagonal,cross);
    if(!bench)std::cout<<std::setprecision(17)<<"draw,copy0_t1,copy0_t4,copy1_t1,copy1_t4\n";
    for(int i=0;i<count;++i){
        for(int j=0;j<stride;++j)box.sweep(field,anchor,arms,diagonal,cross);
        auto y=magnetic(field,l);
        if(!bench){
            std::cout<<i;
            for(double g:y)std::cout<<','<<g;
            std::cout<<'\n';
        }
    }
    if(bench){
        auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<"full-sweep seconds "<<seconds/(warm+count*stride)<<"\n";
    }
}
}

int main(int argc,char** argv){
    using namespace anchor_magnetic;
    if(argc==2&&std::string(argv[1])=="check"){check();return 0;}
    if(argc==2&&std::string(argv[1])=="bench"){run(true,1,0,2,12,1);return 0;}
    if(argc==7&&std::string(argv[1])=="run"){
        run(false,std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),
            std::stoi(argv[5]),std::stoi(argv[6]));
        return 0;
    }
    throw std::invalid_argument("check | bench | run stratum chain warm records stride");
}
