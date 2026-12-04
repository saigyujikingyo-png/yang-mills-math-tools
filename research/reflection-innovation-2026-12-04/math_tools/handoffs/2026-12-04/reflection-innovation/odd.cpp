// Two spatial trials and two time lags on the original Wilson circle.
#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

int main(int argc,char** argv) {
    using namespace prefix34;
    if(argc==2 && std::string(argv[1])=="--check") { test_geometry(); return 0; }
    if(argc!=7) return 2;
    const int l=std::stoi(argv[1]), chain=std::stoi(argv[2]), frames=std::stoi(argv[3]);
    const int warm=std::stoi(argv[4]),stride=std::stoi(argv[5]);
    Random rng(std::stoull(argv[6])+1000000007ULL*l+1000003ULL*chain);
    Geometry geo(l);
    Lattice box(l,nt,true);
    Field field=box.initialize(rng,chain%2);
    for(int j=0;j<warm;++j) box.sweep(field,beta,rng);
    for(int frame=0;frame<frames;++frame) {
        for(int k=0;k<stride;++k) box.sweep(field,beta,rng);
        LocalReads data(geo,box,field);
        std::array<double,16> r{};
        const int vol=geo.v, count=vol*nt;
        for(int t=0;t<nt;++t) for(int site=0;site<vol;++site) {
            const auto index=[&](int dt,int x){return wrap(t+dt,nt)*vol+x;};
            const int previous=(site+vol-l*l)%vol;
            const auto u=[&](int dt){return data.four[index(dt,site)]-data.four[index(dt,previous)];};
            const auto raw=[&](int x){return data.raw[index(0,x)];};
            const int x=site%l,y=(site/l)%l;
            const int xm=site-x+wrap(x-1,l),ym=site+(wrap(y-1,l)-y)*l;
            const double g=raw(site);
            const double neigh=(raw(geo.right[site][0])+raw(xm)+raw(geo.right[site][1])+raw(ym))/4;
            r[0]+=g*g; r[1]+=g*neigh; r[2]+=neigh*neigh;
            for(int lag=1;lag<=2;++lag) {
                const double arm=(u(lag)+u(-lag))/2;
                r[2+lag]+=g*arm; r[4+lag]+=neigh*arm;
            }
            r[7]+=u(-1)*u(1);
            r[8]+=(u(-1)*u(2)+u(-2)*u(1))/2;
            r[9]+=u(-2)*u(2);
            const double d=g-raw(previous);
            r[10]+=d*d; r[11]+=d*(u(1)+u(-1))/2;
            r[12]+=(data.four[index(1,site)]+data.four[index(-1,site)])*g/2;
            r[13]+=data.four[index(-1,site)]*data.four[index(1,site)];
            r[14]+=d*(u(2)+u(-2))/2;
            r[15]+=g;
        }
        for(auto& v:r) v/=count;
        local::emit(r);
    }
    return std::cout.good()?0:4;
}
