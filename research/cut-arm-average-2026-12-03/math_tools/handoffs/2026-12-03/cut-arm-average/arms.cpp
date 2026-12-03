// Conditional averages for both actual arms on the unchanged 288-step confirmation streams.
#include "z2-frozen-engine.hpp"
#include "star.hpp"
using Times=std::array<Three,nt>;
int modt(int i){return (i+nt)%nt;}
void source(const Geometry& g,const Field& f,Times& out){
    Times es{},ms{};
    for(int t=0;t<nt;t++){
        const int a=t*g.v,c=modt(t+1)*g.v;
        Three E{},B{};
        for(int i=0;i<g.v;i++){
            for(int r=0;r<3;r++){
                const int j=(r+1)%3,k=(r+2)%3;
                E[r]+=dot(mul(f[4*(a+i)],f[4*(c+i)+1+r]),
                         mul(f[4*(a+i)+1+r],f[4*(a+g.right[i][r])]));
                B[r]+=dot(mul(f[4*(a+i)+1+j],f[4*(a+g.right[i][j])+1+k]),
                         mul(f[4*(a+i)+1+k],f[4*(a+g.right[i][k])+1+j]));
            }
        }
        for(int r=0;r<3;r++){
            int j=(r+1)%3;
            ms[t][r]=(B[j]-B[r])/g.root;
            es[t][r]=(E[r]-E[j])/g.root;
        }
    }
    for(int t=0;t<nt;t++)for(int r=0;r<3;r++)
        out[t][r]=es[t][r]-es[modt(t+1)][r]+.5*(ms[t][r]-ms[modt(t+2)][r]);
}
// One spatial parity per stage. A temporal pass, when used, is last.
// Only links within the past cone of a read can affect it.
void stage(const Geometry& g,const Lattice& box,Field& f,Random& rng,int parity,bool time){
    for(int t=parity;t<nt;t+=2)
        for(int e=4*t*g.v;e<4*(t+1)*g.v;e+=4)for(int i=1;i<=3;i++)
            box.update_edge(f,e+i,beta,rng);
    if(time)for(int i=0;i<nt*g.v;i++)box.update_edge(f,4*i,beta,rng);
}
struct Rows{
    // 3 versions: raw, cumulative separable, and the deepest single move (invariance diagnostic).
    // 3 distances, 3 star choices, 3 polynomial coefficients, 3 source RMS diagnostics.
    double a[3][3][3][3]{},extra[3][3]{};
    void read(const StarLag& star,const std::array<Times,10>& sig){
        for(int version=0;version<3;version++){
            std::array<Times,3> arm{};
            for(int z=0;z<3;z++){
                int j=1+4*z,first=version==2?j:0,last=version==0?0:j;
                for(int t=0;t<nt;t++)for(int r=0;r<3;r++){
                    double v=0;
                    for(int i=first;i<=last;i++)v+=sig[i][t][r];
                    arm[z][t][r]=v/(last-first+1);
                    extra[version][z]+=arm[z][t][r]*arm[z][t][r]/(3*nt);
                }
            }
            for(int l=0;l<3;l++){
                int b=l==2?4:l;
                for(int t=0;t<nt;t++){
                    for(int r=0;r<3;r++){
                        auto left=[&](int z){return -arm[z][modt(t-3-4*z)][r];};
                        auto right=[&](int z){return arm[z][modt(t+b+2+4*z)][r];};
                        const double x=left(2),y=right(2),c=left(1)-left(0),d=right(1)-right(0);
                        for(int w=0;w<3;w++){
                            int h=w==0?3:4+w;
                            double q=(star.prob[t][h]+star.prob[modt(t+b)][h])/(6*nt);
                            a[version][l][w][0]+=q*(x*y);
                            a[version][l][w][1]+=q*(x*d+y*c);
                            a[version][l][w][2]+=q*(c*d);
                        }
                    }
                }
            }
        }
    }
    void show()const{
        for(auto& v:a)for(auto& l:v)for(auto& w:l)for(double x:w)std::cout<<','<<x;
        for(auto& e:extra)for(double x:e)std::cout<<','<<x;
    }
};
int main(int argc,char**argv){
    if(argc!=4)return 2;
    int L=std::stoi(argv[1]),id=std::stoi(argv[2]),n=std::stoi(argv[3]);
    if((L!=4&&L!=6)||id<0||id>31||n<1||n>96)return 3;
    Geometry g(L);Lattice box(L,nt,true);
    Random outer(95383511820843ULL+1000000007ULL*L+1000003ULL*id);
    Field f=box.initialize(outer,id%2);
    for(int i=0;i<320;i++)box.sweep(f,beta,outer);
    std::cout<<std::setprecision(17);
    for(int a=0;a<n;a++){
        for(int i=0;i<5;i++)box.sweep(f,beta,outer);
        const StarLag star(g,f);
        Field y=f;
        Random inner(738572402691803ULL+1000000007ULL*L+1000003ULL*id+1009ULL*a);
        std::array<Times,10> s;
        source(g,y,s[0]);
        for(int j=1;j<=9;j++){
            stage(g,box,y,inner,(j+a+id)%2,j%2);
            source(g,y,s[j]);
        }
        Rows z;z.read(star,s);
        std::cout<<id<<','<<a;z.show();std::cout<<'\n';
    }
}
