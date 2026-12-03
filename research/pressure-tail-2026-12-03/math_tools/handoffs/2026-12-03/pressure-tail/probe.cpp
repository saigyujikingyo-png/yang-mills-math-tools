#define main inherited_slab_main
#include "../../../../slabs/heatbath.cpp"
#undef main
#include <iomanip>
#include <stdexcept>

namespace tail {
constexpr int L=12,T=10,V=L*L*L,B=T*V;
using Vector=std::array<std::complex<double>,2>;
void frame(const Slab& box) {
    const auto u=box.snapshot();
    const int len[4]={T,L,L,L}, strides[4]={V,1,L,L*L};
    std::array<double,T> f{},mag{};
    std::array<std::array<Vector,L>,3> coeff{};
    std::array<std::complex<double>,L> phase{};
    for (int k=0;k<L;k++) phase[k]=std::polar(1.,2*std::acos(-1.)*k/L);
    double sum=0;
    for (int s=0;s<B;s++) {
        int a[4]={s/V,s%L,s/L%L,s/(L*L)%L}, next[4];
        for(int k=0;k<4;k++)next[k]=s+strides[k]*(1-len[k]*(a[k]==len[k]-1));
        double projected[3]={};
        for(int k=0;k<4;k++) for(int h=k+1;h<4;h++) {
            const Q left=mul(u[4*s+k],u[4*next[k]+h]);
            const Q right=mul(u[4*s+h],u[4*next[h]+k]);
            const double p=dot(left,right);
            sum+=p;
            (k==0 ? f : mag)[a[0]]+=p;
            for (int i=1;i<=3;i++) if(i!=k && i!=h) projected[i-1]+=p;
        }
        for(int i=0;i<3;i++) for (int k=0;k<2;k++)
            coeff[i][a[i+1]][k]+=projected[i]*phase[a[1+(i+1+k)%3]];
    }
    double total=0;
    for (int t=0;t<T;t++) {
        f[t]+=.5*(mag[t]+mag[(t+1)%T]);
        total+=f[t];f[t]/=6.*V;
    }
    if (std::abs(total-sum)>1e-6 || std::abs(sum+box.action()-6.*B)>1e-6)
        throw std::logic_error("incorrect action");
    double orbit=0, direct=0;
    for(auto& vectors:coeff) {
        for (auto& v:vectors) {
            const double r=std::sqrt(std::norm(v[0])+std::norm(v[1]));
            if(r>0) for(auto& x:v) x/=r;
        }
        for(int i=0;i<L/2;i++){
            const auto& a=vectors[i];const auto& b=vectors[i+L/2];
            const auto p=std::conj(a[0])*b[0],q=std::conj(a[1])*b[1];
            const double f0=(p+q).real();
            direct+=f0/18.;
            for(int d:{0,4,8}) for(int e:{0,4,8})
                orbit-=std::expm1(((p*phase[d]+q*phase[e]).real()-f0)/100.)/162.;
        }
    }
    for(auto x:f)std::cout<<x<<',';
    std::cout<<direct<<','<<orbit<<'\n';
}
}
int main(int argc,char** argv){
    if(argc!=2) return 2;
    const int i=std::stoi(argv[1]);
    if (i<0 || i>=16) return 3;
    constexpr double beta=2.299188;
    Random rng(86330218472031ULL+7919ULL*i);
    Slab lat(12,10,0.,rng,(i%2)!=0,true);
    std::cout<<std::setprecision(17);
    for(int b=0;b<(i%2?960:640);b++)lat.sweep(beta,rng);
    for(int t=0;t<96;t++){
        for(int j=0;j<4;j++)lat.sweep(beta,rng);
        tail::frame(lat);
    }
    return 0;
}
