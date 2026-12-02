// Ordinary Wilson circles only, measuring the local analytic Haar cut.
#define main original_bulk_engine
#include "../slabs/heatbath.cpp"
#undef main

namespace site_cut {
constexpr int L=12,V=L*L*L;
constexpr double beta=2.299188,d0=.00003224;
int step(int x,int d,int sign){
    int stride=d==1?1:(d==2?L:L*L),i=x/stride%L;
    return x+(((i+sign+L)%L)-i)*stride;
}
double inverse_z(double k2){
    double term=1,sum=1;
    for(int j=1;j<=32;++j){
        term*=.25*k2/(j*(j+1.));
        sum+=term;
        if(term<1e-18*sum)break;
    }
    return 1/sum;
}
std::vector<double> temporal_phi(const std::vector<Q>& u,int n){
    std::vector<double> phi(n*V);
    for(int t=0;t<n;++t)for(int x=0;x<V;++x){
        Q h{};
        int next=(t+1)%n;
        for(int d=1;d<4;++d){
            int prev=step(x,d,-1),fwd=step(x,d,1);
            auto a=mul(mul(u[4*(t*V+x)+d],u[4*(t*V+fwd)]),inverse(u[4*(next*V+x)+d]));
            auto b=mul(mul(inverse(u[4*(t*V+prev)+d]),u[4*(t*V+prev)]),u[4*(next*V+prev)+d]);
            for(int j=0;j<4;++j)h[j]+=a[j]+b[j];
        }
        phi[t*V+x]=inverse_z(beta*beta*dot(h,h));
    }
    return phi;
}
std::array<double,5> measure(const std::vector<Q>& u,int n){
    const auto phi=temporal_phi(u,n);
    std::array<double,5> answer{};
    for(double p:phi){answer[0]+=p;answer[1]+=p*p;}
    if(n==12)for(int t=0;t<n;++t)for(int x=0;x<V;++x){
        double r=phi[t*V+x]*phi[((t+6)%n)*V+x];
        answer[2]+=r;answer[3]+=r*r;answer[4]+=r/(d0+r);
    }
    for(auto& s:answer)s/=n*V;
    return answer;
}
void check(){
    for(double k:{.01,.5,1.,4.,10.,6*beta}){
        if(std::abs(inverse_z(k*k)*2*std::cyl_bessel_i(1.,k)/k-1)>3e-14)
            throw std::runtime_error("analytic Haar normalization");
    }
    Random rng(962001739);
    Slab b(L,6,0,rng,false,true);
    if(std::abs(measure(b.snapshot(),6)[0]-inverse_z(36*beta*beta))>3e-15)
        throw std::runtime_error("six real temporal staples");
    std::cout<<"Bessel Haar integral and ordered-field staples passed\n";
}
void run(int n,int id){
    if((n!=6&&n!=12)||id<0||id>=8)throw std::invalid_argument("time and chain");
    Random rng(5061972035103ULL+137003*n+303413*id);
    Slab box(L,n,0,rng,id%2,true);
    for(int i=0;i<192;++i)box.sweep(beta,rng);
    std::cout<<std::setprecision(15)<<"time,chain,hot,record,phi,phi2,opp,opp2,overlap0\n";
    for(int j=0;j<80;++j){
        for(int k=0;k<4;++k)box.sweep(beta,rng);
        auto vals=measure(box.snapshot(),n);
        std::cout<<n<<','<<id<<','<<id%2<<','<<j;
        for(auto v:vals)std::cout<<','<<v;
        std::cout<<'\n';
    }
}
}
#ifndef YM_COLD_ABSOLUTE_SITE_NO_MAIN
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check")site_cut::check();
    else if(argc==3)site_cut::run(std::stoi(argv[1]),std::stoi(argv[2]));
    else throw std::invalid_argument("check or n chain");
}
#endif
