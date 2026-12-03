// Supplement to frozen 8e742267. No RNG or field mutation. One G per side.
struct Strata {
    // mass, three shifts, four fields x four responses, 10 upper triangle, 5 moments
    static constexpr int width=35;
    std::array<double,2*width> rows{};
    static double cdf(double x) {return .5*std::erfc(-x/std::sqrt(2.));}
    static double phi(double x) {return std::exp(-x*x/2)/std::sqrt(2.*std::acos(-1.));}
    void read(const Geometry& g,const std::vector<Level>& a,int t) {
        int n=a.size();
        auto at=[&](int k)->const Level& {return a[(t+n+k)%n];};
        auto F=[&](int k){return at(k).el-at(k+1).el+(at(k).word[0]-at(k+2).word[0])/2;};
        const auto& y=at(0);
        const double w=1./(3*n), root=std::sqrt(beta*y.strata_norm/g.v);
        if(!(root>0)) throw std::runtime_error("zero gradient, close the row");
        const double p=-y.sp[0]/root,q=-y.sm[0]/root;
        const int bin=(y.word[0]>=0);
        auto dst=rows.data()+width*bin;
        dst[0]+=w;
        dst[1]+=w*(p+q)/2;
        dst[2]+=w*(p*p+q*q)/2;
        dst[3]+=w*root*root/beta;
        Arr<4> plus{p,0,0,0},minus{q,0,0,0};
        for(int i=1;i<4;i++){
            double h=i-2.;
            plus[i]=cdf(p-h); minus[i]=cdf(q-h);
        }
        Arr<4> df{at(1).word[0]-at(-1).word[0],F(2)+F(-4),F(6)+F(-8),F(10)+F(-12)};
        for(int j=0;j<4;j++)for(int i=0;i<4;i++)
            dst[4+4*j+i]+=w*.5*df[j]*(plus[i]-minus[i]);
        int k=20;
        for(int i=0;i<4;i++) for(int j=i;j<4;j++) {
            double cost;
            if(i==0 && j==0) cost=1.+.5*(p-q)*(p-q);
            else if(i==0)cost=.5*((p-q)*(plus[j]-minus[j])+phi(p-j+2.)+phi(q-j+2.));
            else cost=.5*(plus[j]+minus[j]-plus[i]*minus[j]-plus[j]*minus[i]);
            dst[k++]+=w*cost;
        }
        for(int j=0;j<=4;j++) dst[30+j]-=w*F(-2)*F(4*j);
    }
    void show() const {for(double x:rows)std::cout<<','<<x;}
};
