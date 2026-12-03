// Added to the public circle-pins probe in a temporary compilation unit.
// Integrate every link of one winding line on each of two opposite slices.
namespace dual {
using namespace circle;
constexpr int D=12;
using W=std::array<double,D+1>;
struct Table{
    double a[2][D+1][D+1]{};
    void add(const Slab& lat,int n){
        std::vector<std::array<W,3*V>> value(n);
        for(int t=0;t<n;t++)for(int k=0;k<3;k++){
            int stride=k==0?1:k==1?L:L*L;
            for(int s=0;s<V;s++)if(s/stride%L==0){
                W c{}; c.fill(1.);
                Q h=identity;
                for(int z=s, j=0;j<L;j++,z=step(z,k)){
                    Q b=lat.pin_vector(4*(V*t+z)+k+1);
                    double u=std::sqrt(dot(b,b));
                    if(u<1e-14){for(int l=1;l<=D;l++)c[l]=0;continue;}
                    for(auto& v:b)v/=u;
                    h=mul(h,b);
                    // I_(l+1)(x)/I_l(x), evaluated backwards.
                    double x=u*2.510363, q=0.;
                    for(int l=56;l>0;l--){
                        q=x/(2*(l+1)+x*q);
                        if(l<=D)c[l]*=q;
                    }
                }
                double y=1,z=2*h[0],p=1;
                for(int l=1;l<=D;l++){
                    p*=c[l]; c[l]=p*z;
                    double old=z; z=2*h[0]*z-y; y=old;
                }
                value[t][3*s+k]=c;
            }
        }
        const double w=1./(n*3*L*L);
        double direct=0,loss=0;
        for(int t=0;t<n;t++)for(int k=0;k<3;k++){
            const int stride=k==0?1:k==1?L:L*L;
            for(int s=0;s<V;s++)if(s/stride%L==0){
                const W& x=value[t][3*s+k];
                const auto& f=value[(t+n/2)%n];
                const W& y=f[3*s+k];
                W z{};
                for(int j=0;j<3;j++)if(k!=j)for(int shift:{-2,2}){
                    const auto& h=f[3*step(s,j,shift)+k];
                    for(int l=0;l<=D;l++)z[l]+=.25*h[l];
                }
                direct+=.25*w*x[1]*y[1];
                loss+=.25*w*x[1]*(y[1]-z[1]);
                for(int i=0;i<=D;i++)for(int j=i;j<=D;j+=2){
                    a[0][i][j]+=.5*w*(x[i]*y[j]+x[j]*y[i]);
                    a[1][i][j]+=.5*w*(x[i]*z[j]+x[j]*z[i]);
                }
            }
        }
        // The square has to precede the shift and origin averages.
        const auto u=lat.snapshot();
        std::vector<std::array<double,3*V>> raw(n);
        for(int t=0;t<n;t++)for(int k=0;k<3;k++){
            int stride=k==0?1:k==1?L:L*L;
            for(int s=0;s<V;s++)if(s/stride%L==0){
                Q h=identity;
                for(int z=s,j=0;j<L;j++,z=step(z,k))h=mul(h,u[4*(V*t+z)+k+1]);
                raw[t][3*s+k]=h[0];
            }
        }
        double o=0,oo=0;
        for(int t=0;t<n;t++)for(int j=0;j<3;j++)for(int shift:{-2,2}){
            double f=0;
            for(int k=0;k<3;k++)if(j!=k){
                int stride=k==0?1:k==1?L:L*L;
                for(int s=0;s<V;s++)if(s/stride%L==0){
                    const auto& y=raw[(t+n/2)%n];
                    f+=raw[t][3*s+k]*(y[3*s+k]-y[3*step(s,j,shift)+k])/(3*L*L);
                }
            }
            o+=f/(6*n);oo+=f*f/(6*n);
        }
        std::cerr<<std::setprecision(17)<<direct<<','<<loss<<','<<o<<','<<oo<<'\n';
    }
    void write()const{
        for(int l=0;l<2;l++)for(int i=0;i<=D;i++)for(int j=i;j<=D;j+=2)
            std::cerr<<std::setprecision(17)<<a[l][i][j]/96<<'\n';
    }
};
Table tab;
}
