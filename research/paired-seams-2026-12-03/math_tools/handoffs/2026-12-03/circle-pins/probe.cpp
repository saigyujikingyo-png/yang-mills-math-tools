#define main inherited_slab_main
#include "../../../../slabs/heatbath.cpp"
#undef main
#include <iomanip>

namespace circle {
constexpr int L=6,V=L*L*L;
int step(int s,int k,int count=1){
    const int d[3]={1,L,L*L};
    const int h=s/d[k]%L;
    return s+(((h+count+L)%L)-h)*d[k];
}
void record(const Slab& lat,int n){
    const auto u=lat.snapshot();
    auto U=[&](int t,int s,int k)->Q{return u[4*(V*t+s)+1+k];};
    std::vector<std::array<double,3*V>> loop(n);
    std::vector<double> mag(n),wind(n);
    for(int t=0;t<n;t++){
        double A=0,B=0;
        for(int k=0;k<3;k++){
            for(int j=k+1;j<3;j++) for(int s=0;s<V;s++)
                A+=dot(mul(U(t,s,k),U(t,step(s,k),j)),mul(U(t,s,j),U(t,step(s,j),k)));
            double x=0;
            for(int s=0;s<V;s++){
                Q q=identity;
                int z=s;
                for(int j=0;j<L;j++){q=mul(q,U(t,z,k));z=step(z,k);}
                if(z!=s) throw std::logic_error("nonperiodic loop");
                x+=loop[t][3*s+k]=q[0];
            }
            B+=x*x/(V*V);
        }
        mag[t]=A/(3*V);wind[t]=B/3;
    }
    std::array<double,9> out{};
    for(int t=0;t<n;t++){
        double A=mag[t],B=wind[t],G=0,W=0,J=0;
        if(!(n%2)){
            const auto& f=loop[t];
            const auto& g=loop[(t+n/2)%n];
            for(int k=0;k<3;k++)for(int s=0;s<V;s++){
                double x=f[3*s+k],y=g[3*s+k];
                G+=x*y;
                W+=x*g[3*step(s,0,2)+k];
                for(int i=0;i<3;i++) if(i!=k)for(int sign:{-2,2})
                    J+=x*(y-g[3*step(s,i,sign)+k]);
            }
            G/=3*V;W/=3*V;J/=12*V;
        }
        const double z[]={A,A*A,B,B*B,G,G*G,W,W*W,J};
        for(int k=0;k<9;k++)out[k]+=z[k]/n;
    }
    for(int k=0;k<9;k++)std::cout<<out[k]<<(k==8?'\n':',');
}
}
int main(int argc,char** argv){
    if(argc!=3)return 2;
    int n=std::stoi(argv[1]),i=std::stoi(argv[2]);
    if(n<4 || n>8 || i<0 || i>=16)return 3;
    constexpr double beta=2.510363;
    Random rng(9830219485237ULL+100019ULL*n+971ULL*i);
    Slab lat(6,n,0.,rng,i%2,true);
    std::cout<<std::setprecision(17);
    for(int j=0;j<(i%2?768:512);j++)lat.sweep(beta,rng);
    for(int t=0;t<96;t++){
        for(int j=0;j<3;j++)lat.sweep(beta,rng);
        circle::record(lat,n);
    }
    return 0;
}
