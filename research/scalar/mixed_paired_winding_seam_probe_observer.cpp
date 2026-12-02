// Additional read-only field observation; the production heatbath stays in its own TU.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

namespace {
using Q=std::array<double,4>;
constexpr int L=12,V=L*L*L,NCOMP=L*L/2;
Q product(const Q& a,const Q& b){
    return {a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],
            a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]+a[2]*b[0]+a[3]*b[1]-a[1]*b[3],
            a[0]*b[3]+a[3]*b[0]+a[1]*b[2]-a[2]*b[1]};
}
double scalar(const Q& a,const Q& b){
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}
int site_comp(int x){return (L/2)*(x/(L*L))+((x%L+x/L%L)%L)/2;}
}
extern "C" void winding_observe(const Q* field,int n,int id,int record){
    std::array<double,4> out{};
    for(int s=0;s<n/6;++s){
        int t=(6*s+n-1)%n,next=(t+1)%n;
        std::array<double,NCOMP*NCOMP> grouped{};
        for(int x=0;x<V;++x)for(int d=1;d<=3;++d){
            int stride=d==1?1:(d==2?L:L*L);
            int y=x+stride*(x/stride%L==L-1?1-L:1),a=site_comp(x),b=site_comp(y);
            if(a==b)continue;
            if(a>b)std::swap(a,b);
            int e=8*(t*V+x),f=8*(next*V+x)+2*d;
            int rev_d=8*(t*V+x)+2*d,rev_c=8*(t*V+y);
            double value=scalar(product(field[e],field[f]),product(field[rev_d],field[rev_c]));
            grouped[a*NCOMP+b]+=value;
        }
        for(double h:grouped){out[s]+=h;out[2+s]+=h*h;}
    }
    std::fprintf(stderr,"%d,%d,%d,%.17g,%.17g,%.17g,%.17g\n",n,id,record,
                 out[0],out[1],out[2],out[3]);
}
