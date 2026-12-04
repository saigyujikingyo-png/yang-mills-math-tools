#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

int main(int argc,char** argv) {
    using namespace prefix34;
    if(argc==2 && std::string(argv[1])=="--check") { test_geometry(); return 0; }
    if(argc!=7) return 2;
    const int l=std::stoi(argv[1]), chain=std::stoi(argv[2]), frames=std::stoi(argv[3]);
    Random rng(std::stoull(argv[6])+1000000007ULL*l+1000003ULL*chain);
    Geometry geom(l);
    Lattice box(l,nt,true);
    Field f=box.initialize(rng,chain%2);
    for(int i=0;i<std::stoi(argv[4]);++i) box.sweep(f,beta,rng);
    for(int frame=0;frame<frames;++frame) {
        for(int i=0;i<std::stoi(argv[5]);++i) box.sweep(f,beta,rng);
        LocalReads data(geom,box,f);
        std::array<double,13> r{};
        for(int t=0;t<nt;++t) for(int x=0;x<geom.v;++x) {
            const int back=(x+geom.v-l*l)%geom.v;
            const auto idx=[&](int n,int p){return wrap(t+n,nt)*geom.v+p;};
            const auto u=[&](int n){return data.four[idx(n,x)]-data.four[idx(n,back)];};
            const int n0=idx(0,x),nx=idx(0,geom.right[x][0]);
            const double p1=(u(1)+u(-1))/2, p2=(u(2)+u(-2))/2;
            const double g=data.raw[n0],gx=data.raw[nx];
            r[0]+=g*g; r[1]+=g*gx;
            r[2]+=g*p1; r[3]+=data.four[n0]*p2;
            r[4]+=gx*p1; r[5]+=data.four[nx]*p2;
            r[6]+=u(-1)*u(1); r[7]+=(u(-2)*u(1)+u(-1)*u(2))/2; r[8]+=u(-2)*u(2);
            r[11]+=g*(data.four[idx(-1,x)]+data.four[idx(1,x)])/2;
            r[12]+=data.four[idx(-1,x)]*data.four[idx(1,x)];
        }
        for(auto &v:r) v/=(nt*geom.v);
        r[9]=r[3]-r[2]/32; r[10]=r[5]-r[4]/32;
        local::emit(r);
    }
    return std::cout.good()?0:4;
}
