// One local electric star, averaged over choices AFTER applying the weights.
struct StarLag {
    static constexpr int N=7;
    using Weight=Arr<N>;
    std::array<Weight,nt> prob{};
    std::array<double,N*16> rows{};
    explicit StarLag(const Geometry& g,const Field& f) {
        std::vector<Q> force(g.v);
        for(int t=0;t<nt;t++){
            int a=t*g.v,c=((t+1)%nt)*g.v;
            std::fill(force.begin(),force.end(),Q{});
            double electric=0,check=0;
            for(int i=0;i<g.v;i++)for(int j=0;j<3;j++){
                int k=g.right[i][j];
                auto& u=f[4*(a+i)];auto& v=f[4*(a+k)];
                auto& x=f[4*(a+i)+j+1];auto& y=f[4*(c+i)+j+1];
                auto uy=mul(u,y),xv=mul(x,v);
                addq(force[i],mul(xv,inverse(y)));
                addq(force[k],mul(inverse(x),uy));
                electric+=dot(uy,xv);
            }
            for(int i=0;i<g.v;i++){
                const auto& h=force[i];double r2=beta*beta*dot(h,h)/4;
                double t0=beta*dot(h,f[4*(a+i)]); check+=t0/beta;
                // Conditional Haar even moments use r^(2j)/(4^j j!(j+1)!).
                double sum=1,z=1,raw=1,u=1;
                Weight out{}; out[0]=1;
                for(int j=1;j<=48;j++){
                    z*=r2/(j*(j+1));sum+=z;
                    if(j==2)out[1]=sum;
                    if(j==4)out[2]=sum;
                    if(j==6)out[3]=sum;
                    if(j==9)out[4]=sum;
                    if(j<=6){u*=t0*t0/((2*j)*(2*j-1));raw+=u;}
                }
                for(int j=0;j<5;j++)out[j]/=sum;
                out[5]=raw/std::cosh(t0);out[6]=1;
                if(!(r2<48 && out[3]>=.5 && out[4]>=.9 && z<1e-28))throw std::runtime_error("star check");
                for(int j=0;j<N;j++)prob[t][j]+=out[j]/g.v;
            }
            if(std::abs(check-2*electric)>1e-9)throw std::runtime_error("transport sign");
            for(int i=0;i<N;i++)rows[16*i]+=prob[t][i]/nt;
        }
    }
    void read(const std::vector<Level>& a,int t){
        auto at=[&](int j)->const Level&{return a[(t+j+nt)%nt];};
        auto F=[&](int k){return at(k).el-at(k+1).el+(at(k).word[0]-at(k+2).word[0])/2;};
        for(int b:{0,1,4}){
            double x=-F(-3),y=F(b+2),A=-F(-11),B=F(b+10),C=-F(-7)-x,D=F(b+6)-y;
            Arr<5> v{at(0).word[0]*at(b+1).word[0],x*y,A*B,A*D+B*C,C*D};
            for(int i=0;i<N;i++){
                double q=.5*(prob[t][i]+prob[(t+b)%nt][i]);
                for(int j=0;j<5;j++)rows[16*i+1+5*(b==4?2:b)+j]+=q*v[j]/(3*nt);
            }
        }
    }
    void show()const{for(double x:rows)std::cout<<','<<x;}
};
