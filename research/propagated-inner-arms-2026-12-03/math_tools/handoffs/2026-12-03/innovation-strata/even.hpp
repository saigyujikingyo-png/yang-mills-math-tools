// t is the complete sum across ONE electric time cut. Never average t before q(t).
struct EvenCuts {
    static constexpr int K=5;
    using W=Arr<K>;
    // left-right reduced products for M, Pv, and coefficients of u^0,u^1,u^2 for Pz2.
    std::array<W,nt> cuts{};
    std::array<double,5*(K+K*(K+1)/2)> rows{};
    explicit EvenCuts(const Geometry& g,const Field& f) {
        double cap=beta*3*g.v;
        int top=2*(int(cap)/2);
        while(top+2<=cap || (top+2-cap)*(top+2-cap)<=20*(top+2+cap))top+=2;
        std::array<int,4> deg{2*int(.55*cap/2),2*int(.60*cap/2),2*int(.65*cap/2),top};
        for(int t=0;t<nt;t++){
            double x=0;
            int b=t*g.v,c=(t+1)%nt*g.v;
            for(int i=0;i<g.v;i++)for(int j=0;j<3;j++){
                x+=dot(mul(f[4*(b+i)],f[4*(c+i)+1+j]),mul(f[4*(b+i)+1+j],f[4*(b+g.right[i][j])]));
            }
            long double m=beta*x,z=m*m,u=1.,p=1.,den=std::cosh(m);
            int a=0;
            for(int j=2;j<=top;j+=2){
                u*=z/(j*(j-1));p+=u;
                if(j==deg[a]){cuts[t][a]=double(p/den);++a;}
            }
            cuts[t][4]=1.;
            if(!(std::isfinite(den) && a==4 && cuts[t][3]>.99999999 && cuts[t][3]<1.00000001))
                throw std::runtime_error("check long-double range and cut");
        }
    }
    void read(const std::vector<Level>& a,int t){
        auto at=[&](int j)->const Level&{return a[(t+j+nt)%nt];};
        auto F=[&](int k){return at(k).el-at(k+1).el+(at(k).word[0]-at(k+2).word[0])/2;};
        auto pair=[&](int l,int r){
            double x=-F(l-3),y=F(r+1);
            double A=-F(l-11),B=F(r+9),C=-F(l-7)-x,D=F(r+5)-y;
            return W{at(l).word[0]*at(r).word[0],x*y,A*B,A*D+B*C,C*D};
        };
        auto one=pair(0,1),two=pair(-1,1);
        const auto &p=cuts[(t+nt-1)%nt],&q=cuts[t];
        int pos=0; double h=1./(3*nt);
        for(int i=0;i<K;i++)for(int j=0;j<5;j++)rows[pos++]+=h*q[i]*one[j];
        for(int i=0;i<K;i++) for(int k=i;k<K;k++)for(int j=0;j<5;j++)
            rows[pos++]+=h*.5*(p[i]*q[k]+p[k]*q[i])*two[j];
    }
    void show() const {for(double x:rows)std::cout<<','<<x;}
};
