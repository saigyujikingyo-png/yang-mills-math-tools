// Pinned ordinary Wilson heatbath and same rest-frame words as round 32.
#include "frozen-words.hpp"
#include <deque>

namespace mirror {
constexpr int width=4, blocks=nt/width, lags=7;
using Words=std::array<Three,2>;
using Samples=std::array<Words,nt>;
using Cov=std::array<double,3>;
using Moments=std::array<Cov,lags>;

int wrap(int t){return (nt+t)%nt;}

Samples read(const Field& f, const Geometry& g){
    Samples result{};
    for(int t=0;t<nt;++t){
        auto word=spatial_words(g,f,t);
        const auto& raw=word.rectangle;
        const double mean=(raw[0]+raw[1]+raw[2])/3;
        for(double& r:word.rectangle) r-=mean;
        result[t]={word.magnetic,word.rectangle};
    }
    return result;
}
Cov pair(const Words& a,const Words& b){
    Cov result{};
    for(int k=0;k<3;++k){
        result[0]+=a[0][k]*b[0][k]/3;
        result[1]+=(a[0][k]*b[1][k]+a[1][k]*b[0][k])/6;
        result[2]+=a[1][k]*b[1][k]/3;
    }
    return result;
}
Words difference(const Words& a,const Words& b){
    Words z{};
    for(int w=0;w<2;++w)for(int k=0;k<3;++k)z[w][k]=a[w][k]-b[w][k];
    return z;
}
void accumulate(Cov& out,const Cov& in,double weight){
    for(int c=0;c<3;++c)out[c]+=weight*in[c];
}
Moments all_pairs(const Samples& obs){
    Moments result{};
    for(int j=0;j<lags;++j)
        for(int t=0;t<nt;++t)accumulate(result[j],pair(obs[t],obs[wrap(t+j)]),1./nt);
    return result;
}
void update(Field& inner,const Lattice& box,int volume,int offset,std::deque<Random>& streams){
    for(int i=0;i<blocks;++i){
        for(int pos=0;pos<width;++pos){
            int t=wrap(offset+width*i+pos);
            for(int x=0;x<volume;++x){
                int e=4*(t*volume+x);
                box.update_edge(inner,e,beta,streams[i]);
                if(pos>0)for(int h=1;h<4;++h)box.update_edge(inner,e+h,beta,streams[i]);
            }
        }
    }
}
void write(const Moments& x){
    for(const auto& row:x)std::cout.write(reinterpret_cast<const char*>(row.data()),3*sizeof(double));
}
void emit(const Samples& sums,const Cov& diagonal,int draws,int offset){
    Moments result{};
    accumulate(result[0],diagonal,1./draws);
    Cov signed_diff{};
    for(int i=0;i<blocks;++i){
        const int b=offset+width*i;
        for(int j=1;j<lags;++j){
            int l=j/2,r=j-l;
            accumulate(result[j],pair(sums[wrap(b-l)],sums[wrap(b+r)]),.5/(blocks*draws*draws));
            accumulate(result[j],pair(sums[wrap(b-r)],sums[wrap(b+l)]),.5/(blocks*draws*draws));
        }
        auto odd=difference(sums[wrap(b+1)],sums[wrap(b+3)]);
        auto mid=difference(sums[wrap(b-2)],sums[wrap(b+6)]);
        accumulate(signed_diff,pair(odd,mid),.5/(blocks*draws*draws));
    }
    for(int c=0;c<3;++c){
        if(std::abs(result[3][c]-result[5][c]-signed_diff[c])>2e-13)
            throw std::logic_error("signed odd-midpoint contraction");
    }
    write(result);
    std::cout.write(reinterpret_cast<const char*>(signed_diff.data()),3*sizeof(double));
}
void frame(const Geometry& g,const Lattice& box,const Field& outer,int id,int n,U64 innerseed){
    int offset=(id+n)%width;
    Field f=outer;
    std::deque<Random> streams;
    for(int b=0;b<blocks;++b)streams.emplace_back(mix(innerseed+1000ULL*n+b));
    auto obs=read(outer,g);
    write(all_pairs(obs));
    Samples sum{};
    Cov diagonal{};
    for(int d=1;d<=12;++d){
        if(d>1){update(f,box,g.v,offset,streams);obs=read(f,g);}
        for(int t=0;t<nt;++t){
            accumulate(diagonal,pair(obs[t],obs[t]),1./nt);
            for(int w=0;w<2;++w)for(int k=0;k<3;++k)sum[t][w][k]+=obs[t][w][k];
        }
        if(d==1||d==4||d==12)emit(sum,diagonal,d,offset);
    }
    for(int i=0;i<blocks;++i)for(int x=0;x<g.v;++x)for(int h=1;h<=3;++h){
        int e=4*((offset+width*i)*g.v+x)+h;
        if(f[e]!=outer[e])throw std::logic_error("changed boundary");
    }
}
}
#ifndef REST_PAIR_LIBRARY
int main(int argc,char** argv){
    if(argc!=4)return 2;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    if((l!=4&&l!=6)||id<0||id>=16||frames<1||frames>16)return 3;
    const U64 shift=1000000007ULL*l+1000003ULL*id;
    Geometry g(l); Lattice box(l,nt,true);
    Random rng(628450392417113ULL+shift);
    Field f=box.initialize(rng,id%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i){
        for(int k=0;k<5;++k)box.sweep(f,beta,rng);
        mirror::frame(g,box,f,id,i,904722517306147ULL+shift);
    }
    return std::cout.good()?0:4;
}
#endif
