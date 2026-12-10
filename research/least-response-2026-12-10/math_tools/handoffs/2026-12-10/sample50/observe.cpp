// The frozen vacuum arms use the original six-staple Wilson heat bath.
#include "denominator.inc"

namespace band {
using namespace denominator;
constexpr int stride3=3, nw=N/stride3;
constexpr double lambda=152495694./268435456.;
using Pair=std::array<double,2>;
using Triple=std::array<double,3>;
using Components=std::array<Triple,3>;
using Levels=std::array<std::array<Triple,L>,3>;

double harmonic(int j,int power) {
    auto coeff=[](int k){return k<0?0.:bessel.coefficient[k];};
    const auto linear=[&](int k){return k<0?0.:(coeff(k-1)+coeff(k+1))/2;};
    if(power==1) return linear(j);
    return (linear(j-1)+linear(j+1))/2-lambda*linear(j);
}

Pair conditional(const std::array<Q,4>& u,const std::array<Q,4>& st,bool reference) {
    const Q ab=mul(u[0],u[1]), dc=mul(u[3],u[2]);
    const std::array<Q,4> detour={mul(dc,inverse(u[1])),mul(inverse(u[0]),dc),
                                 mul(inverse(u[3]),ab),mul(ab,inverse(u[2]))};
    std::array<Q,4> axes{};
    std::array<LongModes,4> mult{};
    for(int i=0;i<4;++i){
        for(int k=0;k<4;++k) axes[i][k]=st[i][k]-detour[i][k];
        const double h=std::sqrt(dot(axes[i],axes[i]));
        if(!h) return {harmonic(0,1),harmonic(0,2)};
        for(auto &x:axes[i]) x/=h;
        if(reference) mult[i]=ratios(beta*h);
        else {
            const auto v=bessel.at(beta*h);
            std::copy(v.begin(),v.end(),mult[i].begin());
        }
    }
    const double twice=2.*std::clamp(dot(mul(axes[0],axes[1]),mul(axes[3],axes[2])),-1.,1.);
    double previous=0.,current=1.,den=1.;
    Pair numerator={harmonic(0,1),harmonic(0,2)};
    const int last=reference?limit-2:modes;
    for(int j=1;j<=last;++j){
        const double nextchar=twice*current-previous;
        previous=current;current=nextchar;
        const double weight=current*(mult[0][j]*mult[1][j])*(mult[2][j]*mult[3][j]);
        den+=weight*bessel.coefficient[j];
        numerator[0]+=weight*harmonic(j,1);
        numerator[1]+=weight*harmonic(j,2);
    }
    if(den<=.009) throw std::runtime_error("conditional face normalizer");
    return {numerator[0]/den,numerator[1]/den};
}
Levels measure(const Lattice& box,const Field& f,int t,bool interior,bool reference=false) {
    std::array<std::array<Q,3>,V> staples{};
    if(interior)for(int x=0;x<V;++x)for(int d=0;d<3;++d)
        staples[x][d]=box.edge_staple(f,edge(t,x,d));
    constexpr int stride[3]={1,L,L*L};
    Levels levels{};
    std::array<std::array<Pair,V>,3> faces{};
    for(int x=0;x<V;++x)for(int a=0;a<3;++a)for(int b=a+1;b<3;++b){
        const int xa=next(x,a),xb=next(x,b);
        const std::array<Q,4> u={f[edge(t,x,a)],f[edge(t,xa,b)],f[edge(t,xb,a)],f[edge(t,x,b)]};
        Pair word;
        if(interior){
            const std::array<Q,4> h={staples[x][a],staples[xa][b],staples[xb][a],staples[x][b]};
            word=conditional(u,h,reference);
        }else{
            double p=dot(mul(u[0],u[1]),mul(u[3],u[2]));
            word={p,p*(p-lambda)};
        }
        faces[3-a-b][x]=word;
    }
    // c is transverse to the ab plane. No action plaquette meets both sets
    // of four integrated links, since the c separation is two on either torus.
    for(int x=0;x<V;++x)for(int a=0;a<3;++a)for(int b=a+1;b<3;++b){
        const int c=3-a-b;
        const Pair p=faces[c][x];
        const Triple word={p[0],p[1],p[0]*faces[c][next(next(x,c),c)][0]};
        for(int n:{a,b}){
            const int z=x/stride[n]%L;
            const double sign=(n+1)%3==(n==a?b:a)?1.:-1.;
            for(int k=0;k<3;++k) levels[n][z][k]+=sign*word[k]/L;
        }
    }
    return levels;
}
Components global(const Levels& levels) {
    Components words{};
    for(int n=0;n<3;++n)for(auto z:levels[n])for(int k=0;k<3;++k)
        words[n][k]+=z[k]/std::sqrt(double(L));
    return words;
}
template<class R> void emit(const R& v){
    std::cout.write(reinterpret_cast<const char*>(&v),sizeof(v));
}
void geometry() {
    fixture();
    Lattice box(L,N,true);
    Random stream(1390049);
    const auto f=box.initialize(stream,true);
    for(int t:{0,117}){
        const auto raw=measure(box,f,t,false), local=measure(box,f,t,true), full=measure(box,f,t,true,true);
        const auto glob=global(local), unfiltered=global(raw);
        for(int k=0;k<3;++k)for(auto &data:{glob,unfiltered})
            if(std::abs(data[0][k]+data[1][k]+data[2][k])>2e-11)
                throw std::runtime_error("E shear sum");
        // Independent raw path product, opposite orientation, negative displacement
        // represented by a change of dummy summation variable in the plane.
        for(int n=0;n<3;++n){
            auto plaquette=[&](int x,int d){
                auto q=mul(mul(mul(f[edge(t,x,d)],f[edge(t,next(x,d),n)]),
                                  inverse(f[edge(t,next(x,n),d)])),inverse(f[edge(t,x,n)]));
                return q[0];
            };
            for(int z=0;z<L;++z){
                double total=0;
                for(int d:{(n+1)%3,(n+2)%3})for(int x=0;x<V;++x){
                    if((x/(n==0?1:n==1?L:L*L))%L!=z)continue;
                    int y=x;
                    for(int h=0;h<L-2;++h)y=next(y,3-n-d);
                    total+=(d==(n+1)%3?1.:-1.)*plaquette(x,d)*plaquette(y,d);
                }
                if(std::abs(total/L-raw[n][z][2])>2e-11)
                    throw std::runtime_error("displaced raw word");
            }
        }
        const auto old=read(box,f,t,1), oldbare=read(box,f,t,0);
        for(int n=0;n<3;++n){
            if(std::abs(glob[n][0]-old[n])+std::abs(unfiltered[n][0]-oldbare[n])>3e-11)
                throw std::runtime_error("normalized magnetic polarization mismatch");
            for(int z=0;z<L;++z)for(int k=0;k<3;++k)
                if(std::abs(local[n][z][k]-full[n][z][k])>3e-10)
                    throw std::runtime_error("four-edge character integral");
        }
    }
    int t=7;
    auto changed=f;
    std::vector<Q> gauge(N*V);
    for(auto& a:gauge)a=stream.haar();
    for(int ti=0;ti<N;++ti)for(int x=0;x<V;++x)for(int d=0;d<4;++d){
        int to=d?site(ti,next(x,d-1)):site(ti+1,x);
        changed[4*site(ti,x)+d]=mul(mul(gauge[site(ti,x)],f[4*site(ti,x)+d]),inverse(gauge[to]));
    }
    for(bool smooth:{false,true}){
        auto a=measure(box,f,t,smooth),b=measure(box,changed,t,smooth);
        for(int n=0;n<3;++n)for(int z=0;z<L;++z)for(int k=0;k<3;++k)
            if(std::abs(a[n][z][k]-b[n][z][k])>3e-11)throw std::runtime_error("gauge covariance");
    }
    // Changing links outside layers 1 and 2 leaves the unintegrated cut at z=1 unchanged.
    changed=box.initialize(stream,true);
    for(int x=0;x<V;++x)if(x/(L*L)==1||x/(L*L)==2)
        for(int d=0;d<3;++d) changed[edge(t,x,d)]=f[edge(t,x,d)];
    if(measure(box,f,t,false)[2][1]!=measure(box,changed,t,false)[2][1])
        throw std::runtime_error("central readable word used a hidden link");
}
void frame(const Lattice& box,const Field& parent,int ch,int fr,int draws,U64 seed) {
    const auto id=paired::field_id(parent);
    emit(std::array<double,2>{double(id[0]),double(id[1])});
    Field field=parent;
    const int first=(ch+fr)%stride3;
    for(int block=0;block<nw;++block){
        const int wall=first+stride3*block;
        emit(measure(box,parent,wall,false));
        std::array<Components,2> average{};
        Random rng(mix(seed+block));
        for(int i=0;i<draws;++i){
            if(i) sweep(box,field,wall,stride3,rng);
            for(int k=0;k<2;++k){
                auto row=global(measure(box,field,wall+k+1,true));
                for(int n=0;n<3;++n)for(int j=0;j<3;++j)average[k][n][j]+=row[n][j]/draws;
            }
        }
        emit(average);
    }
}
}
int main(int argc,char** argv){
    using namespace band;
    if(argc==2 && std::string(argv[1])=="--fixture"){geometry();return 0;}
    if(argc!=9)return 2;
    int ch=std::stoi(argv[1]), nf=std::stoi(argv[2]), warm=std::stoi(argv[3]);
    int skip=std::stoi(argv[4]), draws=std::stoi(argv[5]), code=std::stoi(argv[6]);
    if(code!=L || ch<0 || nf<1 || draws<1)return 2;
    auto offset=paired::stream_offset(L,ch);
    Random rng(std::stoull(argv[7])+offset);
    U64 inner=std::stoull(argv[8])+offset;
    Lattice box(L,N,true);
    auto f=box.initialize(rng,ch%2);
    for(int k=0;k<warm;++k) box.sweep(f,beta,rng);
    for(int fr=0;fr<nf;++fr){
        for(int k=0;k<skip;++k)box.sweep(f,beta,rng);
        frame(box,f,ch,fr,draws,inner+fr*1000ULL);
    }
    return std::cout.good()?0:3;
}
