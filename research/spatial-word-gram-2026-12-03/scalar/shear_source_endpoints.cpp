// Same Wilson chains, with a genuinely two-endpoint word at t-1,t+1.
#define YM_SOURCE_BRIDGE_NO_MAIN
#include "shear_source_bridge.cpp"

namespace {
struct Faces {
    double lower, upper, rectangle;
};

void endpoints(const boundary::Field& field,const Observer& box) {
    const int v=box.v, t=box.t;
    const auto& plus=box.plus;
    std::vector<std::array<Faces,2>> faces(v*t);
    std::vector<Pair> center(t);
    std::vector<double> product(t),electric(t),bond(t),source(t);
    for (int s=0;s<v*t;++s) {
        int n=s/v, up=plus[s][3], up2=plus[up][3];
        for (int dir=1;dir<=2;++dir) {
            int right=plus[s][dir], ru=plus[right][3], sign=dir==1?1:-1;
            Q lo=mul(field[4*s+dir],field[4*right+3]);
            Q hi=mul(field[4*up+dir],field[4*ru+3]);
            Q back=mul(field[4*up+3],field[4*up2+dir]);
            Faces row={dot(lo,mul(field[4*s+3],field[4*up+dir])),
                       dot(hi,back),dot(mul(lo,field[4*ru+3]),mul(field[4*s+3],back))};
            faces[s][dir-1]=row;
            center[n][0]+=sign*row.lower/v;
            center[n][1]+=sign*row.rectangle/v;
            electric[n]+=sign*dot(mul(field[4*s],field[4*plus[s][0]+dir]),
                                   mul(field[4*s+dir],field[4*right]))/v;
        }
    }
    const auto wrap=[&](int n){return (n+t)%t;};
    for (int n=0;n<t;++n) {
        bond[n]=electric[n]+(center[n][0]+center[wrap(n+1)][0])/2;
        for (int i=0;i<v;++i) for (int dir=0;dir<2;++dir) {
            const auto& l=faces[v*wrap(n-1)+i][dir];
            const auto& r=faces[v*wrap(n+1)+i][dir];
            product[n]+=(dir==0?1.:-1.)*(l.upper*r.rectangle+r.upper*l.rectangle)/(4*v);
        }
    }
    for (int n=0;n<t;++n) source[n]=bond[n]-bond[wrap(n+1)];
    auto emit=[&](auto fun){
        double sum=0.;
        for (int n=0;n<t;++n) sum+=fun(n);
        std::cout<<','<<v*sum/t;
    };
    for (int a:{0,1}) for (int k=0;k<=12;++k)
        emit([&](int n){return product[n]*(center[wrap(n-2*k)][a]+center[wrap(n+2*k)][a])/2;});
    for (int a:{0,1}) emit([&](int n){return center[n][a]*center[n][a];});
    emit([&](int n){return product[n]*product[n];});
    emit([&](int n){double a=(center[wrap(n-1)][0]+center[wrap(n+1)][0])/2;return a*a;});
    for (int j:{1,2,3,6,10})
        emit([&](int n){return center[n][0]*(source[wrap(n+j)]-source[wrap(n-j-2)])/2;});
    std::cout<<'\n';
}
}

int main(int argc,char** argv) {
    bool fixture=argc==2 && std::string(argv[1])=="--fixture";
    if (!fixture && argc!=8) throw std::invalid_argument("L period chain frames warmup stride seed");
    int l=fixture?4:std::stoi(argv[1]), t=fixture?32:std::stoi(argv[2]);
    int c=fixture?1:std::stoi(argv[3]), draws=fixture?1:std::stoi(argv[4]);
    int warm=fixture?0:std::stoi(argv[5]), stride=fixture?1:std::stoi(argv[6]);
    if (l<4 || l%2 || t<26 || c<0 || draws<1 || warm<0 || stride<1)
        throw std::invalid_argument("incompatible geometry or chain");
    Random rng(fixture?39588597ULL:std::stoull(argv[7])+1000000007ULL*l+1000003ULL*c);
    boundary::Lattice lattice(l,t,true);
    Observer box(l,t);
    auto field=lattice.initialize(rng,c%2!=0);
    for (int n=0;n<warm;++n) lattice.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for (int i=0;i<draws;++i) {
        for (int k=0;k<stride;++k) lattice.sweep(field,beta,rng);
        if (fixture) std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(Q));
        std::cout<<c<<','<<i;
        endpoints(field,box);
    }
}
