// Keep both off-diagonal products and both directions of the cut.
struct Probe {double a,b,d,e;};
Probe symbol(double x,double y,double z){
    const double a=.25*(x*x-2*y*y+z*z),b=.5*y*(x-z);
    const double w=a*a+b*b;
    if(w>1+1e-13)throw std::runtime_error("not a contraction");
    // sin(j asin(r))/r at odd j, including the polynomial limit at r=0.
    double c=2-4*w,old=-1,now=1,sum=0;
    for(int j=1;j<128;j+=2){
        sum+=(128-j)*now/j;
        double nxt=c*now-old;old=now;now=nxt;
    }
    double h=(1273./128000)*sum;
    for(int n=0;n<3;n++)h*=.5*(3-w*h*h);
    if(w*h*h>1+1e-12)throw std::runtime_error("Fejer bound");
    return {a,b,a*h,b*h};
}
Row read(const Tape& g,int offset,int t){
    Row a{};
    for(int l:{offset,offset+M})for(int k=0;k<3;k++){
        auto& u=g[(l+T-t)%T][k];auto& v=g[(l+t)%T][k];auto& cut=g[l][k];
        std::array<Probe,V> probes{};
        for(int x=0;x<V;x++)probes[x]=symbol(cut[x],cut[adv(x,k,1)],cut[adv(x,k,2)]);
        for(int x=0;x<V;x++){
            const int y=adv(x,k,1),z=adv(x,k,2),p=adv(x,k,-1);
            const auto& b=probes[x];const auto& c=probes[p];
            double xx=u[x]*v[x],yy=u[y]*v[y],zz=u[z]*v[z];
            double xy=u[x]*v[y]+u[y]*v[x],yz=u[y]*v[z]+u[z]*v[y];
            double A=.25*(xx-2*yy+zz),B=.25*(xy-yz);
            a[0]+=xx;a[1]+=.5*xy;a[2]+=.5*(u[x]*v[z]+u[z]*v[x]);
            a[3]+=A*b.d;a[4]+=B*b.e;a[5]+=A*b.a;a[6]+=B*b.b;
            a[7]+=.25*(xx-yy)*(b.d-c.d);a[8]+=.25*xy*(b.e-c.e);
            a[9]+=.25*(xx-yy)*(b.a-c.a);a[10]+=.25*xy*(b.b-c.b);
            a[11]+=(std::abs(cut[x])>std::abs(cut[y]))*(xx-yy);
        }
    }
    for(double& x:a)x/=(6*V);
    return a;
}
