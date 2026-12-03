// Four independent draws in separate AVX2 lanes. All coordinate orders match node.cpp.
#include <immintrin.h>
namespace fork_motion {
typedef double Lane __attribute__((vector_size(32)));
struct VQ { Lane a,b,c,d; };
inline Lane repeat(double x){return Lane{x,x,x,x};}
inline VQ lift(const Q& u){return {repeat(u[0]),repeat(u[1]),repeat(u[2]),repeat(u[3])};}
inline VQ times(const VQ& x,const VQ& y){
    return {x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,
            x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,
            x.a*y.c+x.c*y.a+x.d*y.b-x.b*y.d,
            x.a*y.d+x.d*y.a+x.b*y.c-x.c*y.b};
}
inline Lane inner4(const VQ& x,const VQ& y){return x.a*y.a+x.b*y.b+x.c*y.c+x.d*y.d;}
inline VQ div4(const VQ& x,Lane r){return {x.a/r,x.b/r,x.c/r,x.d/r};}
struct Batch{
    const Arm& arm;
    std::vector<VQ> u;
    Batch(const Arm& a):arm(a),u(a.box.links.size()){
        for(size_t i=0;i<u.size();++i)u[i]=lift(a.box.links[i].value);
    }
    inline VQ read(int k)const{
        const VQ& x=u[std::abs(k)-1];
        return k>0 ? x:VQ{x.a,-x.b,-x.c,-x.d};
    }
    Lane delta(double s){
        Lane z{};
        for(int i=0;i<V;++i)for(int d=0;d<3;++d){
            int y=sites[i].next[d];
            const auto& l=arm.delta[i][d];
            z+=inner4(times(u[at(2,i,0)],lift(l)),times(u[at(2,i,d+1)],u[at(2,y,0)]));
            Q q;
            for(int j=0;j<4;++j)q[j]=arm.start[i][d][j]+s*l[j];
            u[at(3,i,d+1)]=lift(q);
        }
        return z*coupling;
    }
    template<bool heat> void sweep(Random (&rng)[4]){
        for(int k=0,N=arm.box.dynamic.size();k<N;++k){
            int i=arm.box.dynamic[arm.sign>0?k:N-1-k];
            VQ& q=u[i];VQ h{};
            for(const auto& p:arm.box.links[i].paths){
                auto t=times(times(read(p[0]),read(p[1])),read(p[2]));
                h.a+=t.a;h.b+=t.b;h.c+=t.c;h.d+=t.d;
            }
            Lane uu=inner4(h,h);
            if(_mm256_movemask_pd(_mm256_cmp_pd(uu,_mm256_setzero_pd(),_CMP_GT_OQ))!=15)
                throw std::runtime_error("zero staple in packed replay");
            if constexpr(heat){
                Lane r=_mm256_sqrt_pd(uu);
                VQ v;
                for(int k=0;k<4;++k){
                    Q t=rng[k].central(coupling*r[k]);
                    v.a[k]=t[0];v.b[k]=t[1];v.c[k]=t[2];v.d[k]=t[3];
                }
                q=times(div4(h,r),v);
            }else{
                Lane l=(2.*inner4(q,h))/uu;
                VQ y={l*h.a-q.a,l*h.b-q.b,l*h.c-q.c,l*h.d-q.d};
                q=div4(y,_mm256_sqrt_pd(inner4(y,y)));
            }
        }
    }
};
void runpack(const std::string& path,int pair,int draw,int replica,int dir,std::uint64_t base,int n,int block){
    int offset=pair*2+(draw==48);
    Random coin(33129947ULL+offset);
    int sign=coin.uniform()<.5?1:-1;
    auto a=read_field(path,2*pair,draw),b=read_field(path,2*pair+1,draw);
    const auto& y=sign>0?a[3]:b[3];const auto& v=sign>0?b[3]:a[3];
    auto h=relative(y.frame,v.frame);
    Graph(y.spatial,v.spatial).ascend(h,64);
    if(fallbacks)throw std::runtime_error("unexpected fallback");
    if(replica)for(auto& x:h)x=inverse(x);
    std::uint64_t s=base+10000*offset+10*replica+(dir<0);
    Random rng[4]={Random(s),Random(s+100),Random(s+200),Random(s+300)};
    Arm arm(replica?b:a,replica?a:b,dir,sign,h,rng[0]);
    Batch t(arm);
    Lane w{};
    for(int j=1;j<=n;++j){
        int node=sign>0?j:n-j;
        w+=double(sign)*t.delta(double(node)/n)/double(n);
        if(j==n)break;
        if(node%block)t.sweep<false>(rng);
        else t.sweep<true>(rng);
    }
    for(int f=0;f<4;++f)
        std::cout<<pair<<','<<draw<<','<<sign<<','<<f<<','<<replica<<','<<dir<<','<<s+100*f<<','<<w[f]<<'\n';
}
}
int main(int argc,char** argv){
    if(argc!=9)return 2;
    std::cout<<std::setprecision(17);
    fork_motion::runpack(argv[1],std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),
        std::stoi(argv[5]),std::stoull(argv[6]),std::stoi(argv[7]),std::stoi(argv[8]));
}
