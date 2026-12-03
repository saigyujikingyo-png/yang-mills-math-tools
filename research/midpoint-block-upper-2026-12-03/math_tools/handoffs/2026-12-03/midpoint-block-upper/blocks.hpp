// Same externally propagated v on both sides of a genuine length-b interval.
// Each test is a sum of local one/two-face functions. Keep all signed spatial products.
struct Blocks {
    static constexpr int D=6,K=5;
    // For each b : 21 costs, 30 responses, 6 endpoint test diagnostics, 23 W moments shared.
    std::array<double,2*(21+30+6)+23> sums{};
    std::array<Arr<D>,nt> h{};
    void build(const Geometry& g,const Field& u,const std::vector<Level>& a){
        for(int t=0;t<nt;t++){
            h[t]={a[t].word[0],a[t].word[1],a[t].word[2],0.,0.,0.};
            int base=t*g.v;
            for(int i=0;i<g.v;i++){
                int k=g.right[i][2];
                auto face=[&](int j) {
                    return dot(mul(u[4*(base+i)+j+1],u[4*(base+g.right[i][j])+3]),
                                 mul(u[4*(base+i)+3],u[4*(base+k)+j+1]));
                };
                double x=face(0),y=face(1);
                h[t][3]+=(x-y)*(x+y-1.)/g.root;
                h[t][4]+=(x-y)*(x-y)*(x-y)/g.root;
                h[t][5]+=((x>0.)-(y>0.))/g.root;
            }
        }
    }
    void read(const std::vector<Level>& a,int t){
        auto at=[&](int k)->const Level&{return a[(t+k+nt)%nt];};
        auto F=[&](int k){return at(k).el-at(k+1).el+(at(k).word[0]-at(k+2).word[0])/2;};
        double w=1./(3*nt);
        int col=0;
        for(int b: {1,4}){
            auto &x=h[t],&y=h[(t+b)%nt];
            Arr<D> m{};
            for(int i=0;i<D;i++)m[i]=x[i]-y[i];
            gram(sums.data()+col,m,m,w/2);col+=21;
            for(int k: {0,1,2,5,9}){
                double df=-F(-k-2)-F(b+k);
                for(int i=0;i<D;i++)sums[col++]+=w*df*m[i]/2;
            }
            for(int i=0;i<D;i++)sums[col++]+=w*(x[i]*x[i]+y[i]*y[i])/2;
        }
        for(int j=0;j<=22;j++)sums[col++]-=w*F(-2)*F(j);
    }
    void show()const{for(double x:sums)std::cout<<','<<x;}
};
