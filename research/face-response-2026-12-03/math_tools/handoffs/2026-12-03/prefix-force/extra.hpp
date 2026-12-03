// Additional deterministic observations only. All original random streams stay unchanged.
struct Extra {
    std::array<double,21> diff{}, averaged{};
    std::array<double,17> w{};
    std::array<double,31> c{};
    std::vector<double> alt;
    explicit Extra(int n):alt(n,0.){}
    static double transverse(double x) {
        double den=68.;
        for(int i=66;i>=4;i-=2) den=i+x/den;
        return 1./den;
    }
    static Three integrated(const Geometry& g,const Lattice& box,
                            const Field& f,int time,int period) {
        int v=g.v,b=time*v,q=(time+1)%period*v,p=(time+period-1)%period*v;
        std::vector<Q> mean(v),force(v);
        Three result{};
        for(int i=0;i<v;++i)mean[i]=f[4*(b+i)+1];
        for(int i:g.color) {
            int j=g.right[i][0];
            Q h=box.edge_staple(f,4*(b+i)+1);
            Q plus=mul(mul(f[4*(b+i)],f[4*(q+i)+1]),inverse(f[4*(b+j)]));
            Q minus=mul(mul(inverse(f[4*(p+i)]),f[4*(p+i)+1]),f[4*(p+j)]);
            double h2=dot(h,h),a=transverse(beta*beta*h2);
            Q d{}; for(int l=0;l<4;++l) d[l]=plus[l]-minus[l];
            double k=h2>0 ? (1-4*a)*dot(d,h)/h2 : 0.;
            for(int l=0;l<4;++l) {
                mean[i][l]=beta*a*h[l];
                force[i][l]=beta*((1-a)*d[l]-k*h[l])/g.root;
            }
        }
        for(int i=0;i<v;++i) {
            int j=g.right[i][0],ii=i,jj=j;
            Q left=identity,right=identity;
            for(int k=0;k<3;++k) {
                left=mul(left,f[4*(b+ii)+3]);right=mul(right,f[4*(b+jj)+3]);
                ii=g.right[ii][2];jj=g.right[jj][2];
                result[k]+=dot(mul(force[i],right),mul(left,mean[ii]));
                result[k]+=dot(mul(mean[i],right),mul(left,force[ii]));
            }
        }
        return result;
    }
    void read(const Geometry& g,const Lattice& box,const Field& field,
              const std::vector<Level>& a,int t,const Vec& l,const Vec& r) {
        int n=a.size();
        auto at=[&](int k)->const Level& {return a[(t+n+k)%n];};
        auto F=[&](int k) {return at(k).el-at(k+1).el+(at(k).word[0]-at(k+2).word[0])/2;};
        double unit=1./(3*n);
        Three raw{};
        for(int i=0;i<3;++i)raw[i]=at(0).sm[i]-at(0).sp[i];
        Three rb=integrated(g,box,field,t,n);
        for(int i=0;i<7;++i) for(int k=0;k<3;++k) {
            double factor=(r[i]-l[i])*unit/2;
            diff[3*i+k]+=factor*raw[k];
            averaged[3*i+k]+=factor*rb[k];
        }
        for(int i=0;i<=16;++i)w[i]-=unit*F(-2)*F(i);
        alt[t]+=at(0).word[1]/3;
        for(int i=0;i<4;++i) {
            auto a0=at(0).word,ai=at(i).word;
            c[3*i]+=unit*a0[0]*ai[0];
            c[3*i+1]+=unit*(a0[0]*ai[1]+a0[1]*ai[0])/2;
            c[3*i+2]+=unit*a0[1]*ai[1];
        }
        for(int i=0;i<=4;++i)for(int k=0;k<2;++k) {
            int col=i==0?27:(i==1?23:12+2*(i-2));
            c[col+k]+=unit*(at(0).word[k]*F(i)-F(-2)*at(i).word[k])/2;
        }
    }
    void show() {
        int n=alt.size();
        for(int i=0;i<4;++i)for(int t=0;t<n;++t)c[19+i]+=alt[t]*alt[(t+i)%n]/n;
        c[18]=w[4];c[25]=w[2];c[26]=w[3];c[29]=w[0];c[30]=w[1];
        for(double x:diff)std::cout<<','<<x;
        for(double x:averaged)std::cout<<','<<x;
        for(double x:w)std::cout<<','<<x;
        for(double x:c)std::cout<<','<<x;
    }
};
