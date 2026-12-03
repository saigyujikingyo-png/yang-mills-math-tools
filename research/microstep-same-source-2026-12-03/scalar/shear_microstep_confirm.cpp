// Raw separated Wilson words. The two reflected arms use the same bond convention
// as the archived full conditional observer; the color heatbath is integrated only
// in the older color measurements.
#define YM_SOURCE_BRIDGE_NO_MAIN
#include "shear_source_bridge.cpp"

namespace {
void measure(const boundary::Field& field,const Observer& box) {
    const int v=box.v, t=box.t;
    std::vector<double> m(t),u(t),e(t),bond(t),source(t);
    std::vector<Q> z(v);
    for (int n=0; n<t; ++n) {
        int base=n*v;
        for (int i=0; i<v; ++i) z[i]=field[4*(base+i)+3];
        for (int i=0; i<v; ++i) {
            int s=base+i;
            auto words=box.local_words(field,z,base,i);
            m[n]+=words[0]/v;
            u[n]+=(words[1]-17.*words[0]/16)/v;
            for (int j=1; j<=2; ++j)
                e[n]+=(j==1?1.:-1.)*dot(mul(field[4*s],field[4*box.plus[s][0]+j]),
                                           mul(field[4*s+j],field[4*box.plus[s][j]]))/v;
        }
    }
    const auto wrap=[&](int n){return (n+t)%t;};
    for (int n=0; n<t; ++n) bond[n]=e[n]+(m[n]+m[wrap(n+1)])/2;
    for (int n=0; n<t; ++n) source[n]=bond[n]-bond[wrap(n+1)];
    auto emit=[&](auto f) {
        double sum=0;
        for (int n=0; n<t; ++n) sum+=f(n);
        std::cout<<','<<v*sum/t;
    };
    for(int j:{0,1}) emit([&](int n){return -source[wrap(n-2)]*source[wrap(n+j)];});
    for(int j:{0,1}) emit([&](int n){return u[n]*(source[wrap(n+j)]-source[wrap(n-j-2)])/2;});
    emit([&](int n){return u[n]*u[n];});
    std::cout<<'\n';
}
}

int main(int argc,char** argv) {
    if(argc!=8) throw std::invalid_argument("L period chain frames warmup stride seed");
    int l=std::stoi(argv[1]),t=std::stoi(argv[2]),c=std::stoi(argv[3]),frames=std::stoi(argv[4]);
    int warm=std::stoi(argv[5]),stride=std::stoi(argv[6]);
    if(l<4 || l%2 || t<24 || c<0 || frames<1 || warm<0 || stride<1)
        throw std::invalid_argument("invalid design");
    Random rng(std::stoull(argv[7])+1000000007ULL*l+1000003ULL*c);
    boundary::Lattice lattice(l,t,true);
    Observer obs(l,t);
    auto field=lattice.initialize(rng,c%2!=0);
    for(int k=0;k<warm;++k) lattice.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int i=0;i<frames;++i) {
        for(int k=0;k<stride;++k) lattice.sweep(field,beta,rng);
        std::cout<<c<<','<<i;
        measure(field,obs);
    }
}
