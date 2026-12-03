// Replica exchange on the actual doubled time circle. No metadata from any old ladder.
#define SEAM_DRIVER
#include "seam_pilot.cpp"
struct Rep{
    Fld u;
    int label,id,zero=-1;
    double s=0;
};
int main(int argc,char** argv){
    if(argc!=3 && argc!=4)return 2;
    const int L=std::stoi(argv[1]),c=std::stoi(argv[2]);
    const bool grouped=argc==4;
    if(grouped && (std::string(argv[3])!="grouped"||L!=6||c<2))return 2;
    assert(c>=0 && c<4);
    const int K=L==3?12:36, warm=grouped?512:(L==3?256:128), keep=grouped?2048:(L==3?1024:384);
    Geometry box[3]={{L,0},{L,1},{L,2}};
    Random audit(8191);
    for(int i=0;i<3;++i)box[i].check(audit,i);
    Random rng(2026120315000ULL+100*L+c);
    std::vector<Rep> r;
    for(int i=0;i<=K;++i){
        Fld u(2*box[0].links);
        for(int j=0;j<box[0].links;++j)put(u,2*j,c%2?rng.haar():identity);
        r.push_back({std::move(u),8*((i+c)%3),i});
    }
    auto change=[&](Rep& a,double lambda){
        Vec lw{};
        for(int q=0;q<3;++q){
            double d[5]={};
            for(auto p:box[q].last)d[p.bit]+=lambda*box[q].beta*face(a.u,p.edges);
            for(int z=0;z<8;++z) lw[q*8+z]=d[0]+sg(z,1)*d[1]+sg(z,2)*d[2]+sg(z,4)*d[4];
        }
        double best=-1e300;int label=-1;
        for(int k=0;k<24;++k){
            double x=std::max(rng.uniform(),std::numeric_limits<double>::min());
            double v=lw[k]-std::log(-std::log(x));
            if(v>best){label=k;best=v;}
        }
        a.label=label;
    };
    auto local=[&](Rep& a,double lambda,bool reverse){
        if(reverse)change(a,lambda);
        auto& g=box[a.label/8];
        for(int e=0;e<g.links;++e)g.update(a.u,reverse?g.links-1-e:e,a.label%8,rng,lambda);
        if(!reverse)change(a,lambda);
    };
    std::cout<<std::setprecision(17);
    bool rev=false;
    for(int t=0;t<warm+keep;++t){
        if(!grouped||t%64==0)rev=rng.uniform()<.5;
        if(!rev)for(int j=0;j<=K;++j)local(r[j],double(j)/K,false);
        if(!rev)r[0].zero=t;
        for(auto& a:r)a.s=box[0].beta*box[a.label/8].sum(a.u,a.label%8,true);
        std::uint64_t swaps=0;
        for(int pass=0;pass<2;++pass)for(int j=pass^int(rev);j<K;j+=2){
            double logratio=(r[j].s-r[j+1].s)/K;
            if(std::log(std::max(std::numeric_limits<double>::min(),rng.uniform()))<logratio){
                std::swap(r[j],r[j+1]);swaps|=1ULL<<j;
            }
        }
        if(rev)for(int j=0;j<=K;++j)local(r[j],double(j)/K,true);
        if(rev)r[0].zero=t;
        const auto& a=r.back();
        std::cout<<t<<" "<<(t>=warm)<<" "<<rev<<" "<<swaps<<" "
            <<a.id<<" "<<a.label<<" "<<a.zero<<" "<<r[0].id<<" "<<r[0].label<<" "
            <<box[a.label/8].sum(a.u,a.label%8,false)/box[0].all.size()<<'\n';
    }
}
