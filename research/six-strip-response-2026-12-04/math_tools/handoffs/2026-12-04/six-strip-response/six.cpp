// The six-cube specialization of the pinned width-six Wilson bridge.
#include "six_engine.hpp"
namespace six {
using namespace denominator;
using Readers=std::array<std::array<double,L>,2>;
using Basis=std::array<double,6>;
using Gram=std::array<std::array<Basis,6>,2>;
using Rows=std::array<double,30>;
constexpr std::array<int,3> stride={1,L,L*L};

Q mean_edge(const Q& staple) {
    const double norm=std::sqrt(dot(staple,staple)), r=beta*norm;
    if(!norm) return Q{};
    // I_2/I_1. This single-link field can reach 6 beta.
    double tail=0;
    for(int k=35;k>0;--k) tail=r/(2*(k+1)+r*tail);
    auto result=staple;
    for(double& u:result) u*=tail/norm;
    return result;
}
using Means=std::array<std::array<Q,3>,V>;
Means means(const Lattice& box,const Field& f,int t) {
    Means m;
    for(int x=0;x<V;++x) for(int d=0;d<3;++d)
        m[x][d]=mean_edge(box.edge_staple(f,edge(t,x,d)));
    return m;
}
Readers readers(const Field& f,int t,int n,const Means* mu) {
    Readers p{};
    const int a=(n+1)%3,b=(n+2)%3;
    for(int d:{a,b}) {
        const int other=d==a?b:a;
        const double sign=d==a?1.:-1.;
        std::array<std::array<std::array<double,2>,L>,L> loops;
        for(int z=0;z<L;++z) for(int j=0;j<L;++j) {
            int x=z*stride[n]+j*stride[other];
            Q products[2]={identity,identity};
            for(int i=0;i<L;++i) {
                const auto& raw=f[edge(t,x,d)];
                if(mu) {
                    products[i%2]=mul(products[i%2],(*mu)[x][d]);
                    products[1-i%2]=mul(products[1-i%2],raw);
                } else products[0]=mul(products[0],raw);
                x=next(x,d);
            }
            loops[z][j]={products[0][0],mu?products[1][0]:products[0][0]};
        }
        for(int z=0;z<L;++z) for(int j=0;j<L;++j) {
            const auto& u=loops[z][j];
            const auto& h=loops[z][(j+1)%L];
            const auto& q=loops[(z+1)%L][j];
            p[0][z]+=.5*sign*(u[0]*h[1]+u[1]*h[0]);
            p[1][z]+=.5*sign*(u[0]*q[1]+u[1]*q[0]);
        }
    }
    return p;
}
Gram space(const Field& f) {
    Gram row{};
    for(int t=0;t<N;++t) for(int n=0;n<3;++n) {
        auto data=readers(f,t,n,nullptr);
        const auto& h=data[0]; const auto& q=data[1];
        for(int z=0;z<L;++z) {
            auto k=[z](int j){return (z+L+j)%L;};
            Basis pos={h[z],h[k(1)],h[k(2)],h[k(3)],q[z],q[k(1)]};
            Basis neg={h[z],h[k(-1)],h[k(-2)],h[k(3)],q[k(-1)],q[k(-2)]};
            for(int i=0;i<6;++i) for(int j=0;j<6;++j) {
                row[0][i][j]+=.5*(pos[i]*pos[j]+neg[i]*neg[j]);
                row[1][i][j]+=.5*(pos[i]*neg[j]+pos[j]*neg[i]);
            }
        }
    }
    for(auto& mat:row) for(auto& v:mat) for(double& q:v) q/=double(N*3*L);
    return row;
}
Rows temporal(const Lattice& box,Field& f,int t,int epochs,int leaves,Random& rng) {
    Rows out{};
    auto fixed=read(box,f,t,0);
    for(int n=0;n<3;++n) out[27+n]=fixed[n];
    for(int i=0;i<epochs;++i) {
        sweep(box,f,t,width,rng);
        for(int k=1;k<width;++k) {
            auto v=read(box,f,t+k,1);
            for(int n=0;n<3;++n) out[(k-1)*3+n]+=v[n]/(epochs*double(k==3?leaves:1));
            if(k!=1&&k!=5) continue;
            const auto mu=means(box,f,t+k);
            for(int n=0;n<3;++n) {
                const auto wc=readers(f,t+k,n,&mu);
                for(int s=0;s<2;++s) for(double value:wc[s])
                    out[15+((k==1?0:1)*2+s)*3+n]+=value/(L*double(epochs));
            }
        }
        for(int j=1;j<leaves;++j) {
            sweep(box,f,t+2,2,rng);
            auto v=read(box,f,t+3,1);
            for(int n=0;n<3;++n) out[6+n]+=v[n]/(epochs*double(leaves));
        }
    }
    return out;
}
template<class T> void emit(const T& object) {
    std::cout.write(reinterpret_cast<const char*>(&object),sizeof(object));
}
void fixture() {
    Lattice box(L,N,true); Random rng(589144);
    auto f=box.initialize(rng,true),image=f;
    std::vector<Q> gauge(V*N);
    for(Q& q:gauge) q=rng.haar();
    for(int t=0;t<N;++t) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
        int s=site(t,x),v=d?site(t,next(x,d-1)):site(t+1,x);
        image[4*s+d]=mul(mul(gauge[s],f[4*s+d]),inverse(gauge[v]));
    }
    for(int t:{0,N-1}) {
        auto raw=read(box,f,t,0),c=read(box,f,t,1),ref=read(box,f,t,2);
        auto mu=means(box,f,t),image_mu=means(box,image,t);
        for(int n=0;n<3;++n) {
            auto p=readers(f,t,n,nullptr),m=readers(f,t,n,&mu),g=readers(image,t,n,&image_mu);
            double direct=0; Readers other_pairs{};
            for(int d:{(n+1)%3,(n+2)%3}) for(int x=0;x<V;++x) {
                double sign=d==(n+1)%3?1.:-1.;
                Q square=mul(mul(f[edge(t,x,d)],f[edge(t,next(x,d),n)]),
                             inverse(mul(f[edge(t,x,n)],f[edge(t,next(x,n),d)])));
                direct+=sign*square[0]/std::sqrt(double(V));
                auto loop=[&](int at) {
                    Q prod=identity;
                    for(int i=0;i<L;++i){prod=mul(prod,f[edge(t,at,d)]);at=next(at,d);}
                    return prod[0];
                };
                int z=x/stride[n]%L;
                other_pairs[0][z]+=sign*loop(x)*loop(next(x,3-n-d))/L;
                other_pairs[1][z]+=sign*loop(x)*loop(next(x,n))/L;
            }
            if(std::abs(raw[n]-direct)+std::abs(c[n]-ref[n])>2e-12)
                throw std::logic_error("magnetic source or four-link integral");
            for(int s=0;s<2;++s) for(int z=0;z<L;++z)
                if(std::abs(p[s][z]-other_pairs[s][z])+std::abs(m[s][z]-g[s][z])>3e-12)
                    throw std::logic_error("winding base, gauge, or polarization");
        }
    }
    auto gram=space(f);
    for(int i:{0,3}) for(int j=0;j<6;++j)
        if(std::abs(gram[0][i][j]-gram[1][i][j])>1e-12)
            throw std::logic_error("fixed walls");
    for(int left:{0,N-3}) {
        auto one=f,two=f; Random a(391),b(391),c(917);
        sweep(box,two,left+width,width,c);
        sweep(box,two,left,width,b);sweep(box,one,left,width,a);
        for(int t=0;t<N;++t) for(int x=0;x<V;++x) for(int d=0;d<4;++d) {
            int e=4*site(t,x)+d,k=wrap(t-left);
            bool inside=k<width&&(k>0||d==0);
            if((inside&&one[e]!=two[e])||(!inside&&one[e]!=f[e])) throw std::logic_error("slab support");
        }
    }
}
}
int main(int argc,char** argv) {
    using namespace six;
    if(argc==2&&std::string(argv[1])=="--fixture") {fixture();return 0;}
    if(argc!=10) return 2;
    std::string mode=argv[1];
    if(mode!="time"&&mode!="space") return 2;
    int ch=std::stoi(argv[2]),frames=std::stoi(argv[3]),warm=std::stoi(argv[4]),
        stride=std::stoi(argv[5]),epochs=std::stoi(argv[6]),leaves=std::stoi(argv[7]);
    auto offset=paired::stream_offset(L,ch);
    Random rng(std::stoull(argv[8])+offset);
    auto seed=std::stoull(argv[9])+offset;
    Lattice box(L,N,true);
    auto parent=box.initialize(rng,ch%2);
    for(int i=0;i<warm;++i) box.sweep(parent,beta,rng);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<stride;++j) box.sweep(parent,beta,rng);
        const auto fp=paired::field_id(parent);
        emit(std::array<double,2>{double(fp[0]),double(fp[1])});
        if(mode=="space"){emit(space(parent));continue;}
        auto f=parent;
        for(int block=0;block<blocks;++block) {
            Random inner(mix(seed+1000ULL*i+block));
            auto values=temporal(box,f,(i+ch)%width+block*width,epochs,leaves,inner);
            emit(values);
        }
    }
    return std::cout.good()?0:3;
}
