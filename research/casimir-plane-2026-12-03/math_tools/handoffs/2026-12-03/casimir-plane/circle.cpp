// A transverse face and its two-step difference. Independent streams, cuts every fourth slice, spatial period SIDE.
#include <memory>
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "../../../../scalar/mixed_paired_free_arc_boundary.cpp"
namespace mirror {
using boundary::Field;
constexpr int side=SIDE, V=side*side*side,N=side==4?224:(side==6?132:8);
constexpr double beta=2.299188;
using Sheet=std::array<double,12*V>;
using Tape=std::array<Sheet,N>;
int step(int x,int i,int n){
    int w=i==0?1:(i==1?side:side*side);
    return x+w*(((x/w+n+side)%side)-x/w%side);
}
void add(const Field& f,Sheet& out,int t,double weight){
    for(int k=0;k<3;k++){
        int i=(k+1)%3,j=(k+2)%3;
        auto edge=[&](int x,int d){return f[4*(t*V+x)+1+d];};
        double p[V];
        for(int x=0;x<V;x++){
            p[x]=dot(mul(edge(x,i),edge(step(x,i,1),j)),
                     mul(edge(x,j),edge(step(x,j,1),i)));
        }
        for(int x=0;x<V;x++)for(int s=0;s<2;s++){
            int y=step(x,s?j:i,2);
            double dp=weight*(p[x]-p[y])*.5;
            out[(2*k+s)*V+x]+=dp*(-3-beta*(p[x]+p[y]))*.25;
            out[(2*k+s+6)*V+x]+=dp;
        }
    }
}
using Row=std::array<double,20>;
Row read(const Tape& f,int offset,int h,int k){
    Row a{};
    for(int t=0;t<=4;t++)for(int b=offset;b<N;b+=4)for(int sign:{-1,1}){
        auto& l=f[(b-sign*(t/2)+N)%N];
        auto& r=f[(b+sign*(t-t/2)+N)%N];
        for(int i=0;i<6;i++)for(int x=0;x<V;x++){
            int j=V*i+x;
            a[4*t]+=l[j+6*V*h]*r[j+6*V*k];
            a[4*t+1]+=.5*l[j+6*V*h]*(r[6*V*k+V*i+step(x,i/2,1)]+r[6*V*k+V*i+step(x,i/2,-1)]);
            a[4*t+2]+=.5*l[j+6*V*h]*(r[6*V*k+V*i+step(x,i/2,2)]+r[6*V*k+V*i+step(x,i/2,-2)]);
            a[4*t+3]+=.5*l[j+6*V*h]*(r[6*V*k+V*i+step(x,i/2,3)]+r[6*V*k+V*i+step(x,i/2,-3)]);
        }
    }
    for(auto& x:a)x/=(3*N)*V;
    return a;
}
void run(int i,int mode){
    boundary::Lattice lattice(side,N,true);
    auto seed=(mode==1?537103531771393ULL+side*4000000000011ULL:624116775043709ULL+side*4000000000011ULL)+i*1000003ULL;
    Random outer(seed),left(seed+310000000033ULL),right(seed+651000000007ULL);
    auto f=lattice.initialize(outer,i%2);
    int inner=mode==2?3:(mode==1?(N==8?112:80):32);
    for(int j=0;j<(mode==2?3:(i%2?768:512));j++)lattice.sweep(f,beta,outer);
    for(int a=0;a<(mode==2?1:(mode==1?56:32));a++){
        for(int j=0;j<5;j++)lattice.sweep(f,beta,outer);
        Field w=f;
        auto dump=[&](){if(mode==2)std::cout.write((const char*)w.data(),w.size()*sizeof(Q));};
        dump();
        int off=(i+a)%4;
        auto storage=std::make_unique<Tape[]>(2); Tape &raw=storage[0], &avg=storage[1];
        for(int t=0;t<N;t++){
            add(f,raw[t],t,1.);
            if(t%4==off)avg[t]=raw[t];
        }
        for(int j=0;j<inner;j++){
            for(int t=0;t<N;t++){
                int r=(t-off+N)%N;
                Random& rng=(r/4)%2==0?left:right;
                for(int x=t*V;x<(t+1)*V;x++)for(int mu=0;mu<=3;mu++)
                    if(!mu||r%4)lattice.update_edge(w,4*x+mu,beta,rng);
            }
            dump();
            for(int t=0;t<N;t++)if(t%4!=off)add(w,avg[t],t,1./inner);
        }
        for(auto& dat:{read(raw,off,0,0),read(avg,off,0,0),read(avg,off,1,1),read(avg,off,0,1),read(avg,off,1,0)})std::cout.write((const char*)dat.data(),sizeof(dat));
    }
}
}
int main(int argc,char**argv){
    if(argc!=3)return 1;
    mirror::run(std::stoi(argv[1]),std::stoi(argv[2]));
    return 0;
}
