#include "loops.hpp"
constexpr int p=2*d+half;
struct Moments {
    array<double,p> mean{};
    array<array<double,p>,p> cov{};
    array<Row,d> energy{},lower{};
    int n=0;
    void add(const Basis& b,const Field& u,Random& rng,double beta,Grad& der){
        Row lap{},wallobs{};
        Row f=b.read(u,&der,&lap,&wallobs);
        Field v=u;
        // Two positive palindromes hold both walls fixed.
        for(int k=0;k<2;++k)b.refresh(v,rng,beta);
        Row h=b.read(v);
        for(int i=0;i<d;++i)for(int j=0;j<=i;++j)
            lower[i][j]+=.5*(f[i]-h[i])*(f[j]-h[j]);
        Row drift{};
        for(int e=0;e<b.M;++e){
            auto& de=der[e];
            // S = sum(1 - t_p), t_p = Re P_p.
            V force=(de[0]+de[half])*(-1./b.scale[0]);
            for(int i=0;i<d;++i){
                drift[i]+=de[i].dot(force);
                for(int j=0;j<=i;++j)energy[i][j]+=de[i].dot(de[j])/beta;
            }
        }
        array<double,p> x{},delta{};
        for(int i=0;i<d;++i){
            x[i]=f[i]; x[d+half+i]=lap[i]/beta+drift[i];
            if(i<half)x[d+i]=wallobs[i];
        }
        ++n;
        for(int i=0;i<p;++i){
            delta[i]=x[i]-mean[i];
            mean[i]+=delta[i]/n;
            for(int j=0;j<=i;++j)cov[i][j]+=delta[i]*(x[j]-mean[j]);
        }
    }
    std::string write(int box,int id)const{
        std::ostringstream s;
        s<<std::setprecision(14)<<box<<','<<id<<','<<n;
        for(double a:mean)s<<','<<a;
        for(int i=0;i<p;++i)for(int j=0;j<=i;++j)s<<','<<cov[i][j]/n;
        for(auto* m:{&energy,&lower})
            for(int i=0;i<d;++i)for(int j=0;j<=i;++j)s<<','<<(*m)[i][j]/n;
        return s.str()+"\n";
    }
};
int main(){
    Basis small(6),large(8);
    #pragma omp parallel for ordered schedule(dynamic,1)
    for(int j=0;j<4*chains;++j){
        int box=j%4,id=j/4;
        auto& b=box<2?small:large;
        Moments m;
        Grad der;
        Random rng(6253001441ULL+1000003ULL*box+1009ULL*id);
        replay(b,box,id,[&](auto& u){m.add(b,u,rng,betas[box%2],der);});
        #pragma omp ordered
        std::cout<<m.write(box,id)<<std::flush;
    }
}
