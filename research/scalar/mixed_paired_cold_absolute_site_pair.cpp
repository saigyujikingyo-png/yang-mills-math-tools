// Opposite-seam and same-sublattice paired site removals on ordinary Wilson circles.
#define YM_COLD_ABSOLUTE_SITE_NO_MAIN
#include "mixed_paired_cold_absolute_site.cpp"

namespace pair_cut {
using site_cut::L;
using site_cut::V;

struct Neighbors {
    std::array<int,12> near{};
    std::array<int,3> far{};
};

std::array<Neighbors,V> spatial_orbits() {
    std::array<Neighbors,V> result;
    for(int x=0;x<V;++x){
        int k=0;
        for(int a=1;a<=3;++a){
            result[x].far[a-1]=site_cut::step(x,a,L/2);
            for(int b=a+1;b<=3;++b)
                for(int i:{-1,1})for(int j:{-1,1})
                    result[x].near[k++]=site_cut::step(site_cut::step(x,a,i),b,j);
        }
    }
    return result;
}

std::array<double,6> measure(const std::vector<Q>& links,int n,const std::array<Neighbors,V>& sites) {
    auto phi=site_cut::temporal_phi(links,n);
    std::vector<double> weight(phi.size());
    for(int t=0;t<n;++t)for(int x=0;x<V;++x){
        int i=t*V+x;
        weight[i]=n==6?phi[i]:phi[i]*phi[((t+6)%n)*V+x];
    }
    std::array<double,6> sums{};
    auto add_pair=[&](int index,double value){
        sums[index]+=value;sums[index+1]+=value*value;
    };
    for(int t=0;t<n;++t)for(int x=0;x<V;++x){
        double a=weight[t*V+x];
        add_pair(0,a);
        for(int y:sites[x].near)add_pair(2,a*weight[t*V+y]);
        for(int y:sites[x].far)add_pair(4,a*weight[t*V+y]);
    }
    for(int i=0;i<6;++i)sums[i]/=double(n*V)*(i<2?1:(i<4?12:3));
    return sums;
}

void check(){
    site_cut::check();
    auto sites=spatial_orbits();
    const auto parity=[](int v){return (v%L+v/L%L+v/(L*L))%2;};
    for(int x=0;x<V;++x){
        auto near=sites[x].near;
        auto far=sites[x].far;
        std::sort(near.begin(),near.end());std::sort(far.begin(),far.end());
        if(std::adjacent_find(near.begin(),near.end())!=near.end()||
           std::adjacent_find(far.begin(),far.end())!=far.end())
            throw std::runtime_error("repeated spatial displacement");
        for(auto y:near)if(y==x||parity(x)!=parity(y))throw std::runtime_error("near parity");
        for(auto y:far)if(y==x||parity(x)!=parity(y))throw std::runtime_error("far parity");
    }
    Random rng(2152182701ULL);Slab box(L,6,0,rng,true,true);
    const auto links=box.snapshot();
    const auto ref=site_cut::measure(links,6);
    const auto test=measure(links,6,sites);
    if(ref[0]!=test[0]||ref[1]!=test[1])throw std::runtime_error("single-site audit");
    std::cout<<"near 12, half-period 3, same checkerboard, single moments passed\n";
}

void run(int n,int id){
    if((n!=6&&n!=12)||id<0||id>=8)throw std::invalid_argument("time and chain");
    Random rng(5061972035103ULL+137003*n+303413*id);
    Slab box(L,n,0,rng,id%2,true);
    auto sites=spatial_orbits();
    for(int i=0;i<192;++i)box.sweep(site_cut::beta,rng);
    std::cout<<std::setprecision(15)<<"time,chain,hot,record,single,single2,near,near2,far,far2\n";
    for(int j=0;j<80;++j){
        for(int k=0;k<4;++k)box.sweep(site_cut::beta,rng);
        auto values=measure(box.snapshot(),n,sites);
        std::cout<<n<<','<<id<<','<<id%2<<','<<j;
        for(double value:values)std::cout<<','<<value;
        std::cout<<'\n';
    }
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check")pair_cut::check();
    else if(argc==3)pair_cut::run(std::stoi(argv[1]),std::stoi(argv[2]));
    else throw std::invalid_argument("check or n chain");
}
