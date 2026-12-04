namespace fixtures {
using namespace experiment;
double spherical(double r,int order=1) {
    if (!r) return order==1?1.:0.;
    return 2*std::cyl_bessel_i(double(order),r)/r;
}
void close(double x,double y,double tolerance,const char* what) {
    if (!std::isfinite(x) || std::abs(x-y)>tolerance) throw std::runtime_error(what);
}

std::pair<std::vector<double>,std::vector<double>> legendre(int n) {
    std::vector<double> x(n), w(n);
    for (int k=0;k<n;++k) {
        double u=std::cos(M_PI*(k+.75)/(n+.5)),derivative=0;
        for (int it=0;it<8;++it) {
            double a=1,b=u;
            for (int j=2;j<=n;++j) {
                double h=((2*j-1)*u*b-(j-1)*a)/j;
                a=b;b=h;
            }
            derivative=n*(u*b-a)/(u*u-1);
            u-=b/derivative;
        }
        x[k]=u; w[k]=2/((1-u*u)*derivative*derivative);
    }
    return {x,w};
}

std::pair<double,Matrix> quadrature(const Q& p,const Q& q) {
    // Integrate u conditionally given v with the exact one-link Bessel factor;
    // integrate v itself with Haar dS^3 quadrature, independently of characters.
    constexpr int n=28,m=23,l=48;
    const auto [nodes,weights]=legendre(m);
    Matrix result{};
    double den=0;
    for (int a=1;a<=n;++a) for (int b=0;b<m;++b) for (int k=0;k<l;++k) {
        double theta=M_PI*a/(n+1), phi=2*M_PI*k/l;
        double st=std::sin(theta),ct=std::cos(theta),v=nodes[b],h=std::sqrt(1-v*v);
        Q y={ct,st*v,st*h*std::cos(phi),st*h*std::sin(phi)},source{};
        for (int i=0;i<4;++i) source[i]=p[i]+beta*y[i];
        const double r=std::sqrt(dot(source,source));
        double weight=st*st*weights[b]*std::exp(dot(q,y))/((n+1)*l);
        den+=weight*spherical(r);
        double first=r ? weight*spherical(r,2)/r:0;
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) result[i][j]+=first*source[i]*y[j];
    }
    for (auto& row:result) for (auto& x:row) x/=den;
    return {den,result};
}

double character_partition(Q p,Q q) {
    double r=std::sqrt(dot(p,p)),s=std::sqrt(dot(q,q));
    if (!r || !s) return spherical(r)*spherical(s)*spherical(beta);
    double c=dot(p,q)/(r*s),old=0,now=1,total=0;
    for (int j=0;j<=cell::terms;++j) {
        total+=(j+1)*spherical(beta,j+1)*spherical(r,j+1)*spherical(s,j+1)*now;
        double newer=2*c*now-old;old=now;now=newer;
    }
    return total;
}

void moments() {
    const std::array<Q,4> ps={Q{},Q{.5,-2,6.,1.3},Q{7.,0.,-2.,4.},Q{0,1e-8,0,0}};
    const std::array<Q,4> qs={Q{},Q{-1.,4.,2.,3.},Q{-8.,.5,2.,4.},Q{0,.45,0,0}};
    for (unsigned h=0;h<ps.size();++h) {
        const auto& p=ps[h];const auto& q=qs[h];
        const auto both=cell::mixed(p,q);
        const auto [z,truth]=quadrature(p,q);
        close(character_partition(p,q)/z,1.,2e-12,"independent cell normalizer");
        for (int i=0;i<4;++i) for (int j=0;j<4;++j)
            close(both[i][j],truth[i][j],3e-12,"independent full double-link quadrature");
        const double step=.0004;
        double derivative=0;
        for (int a:{-1,1}) for (int b:{-1,1}) {
            auto x=p,y=q; x[1]+=a*step; y[2]+=b*step;
            derivative+=a*b*character_partition(x,y);
        }
        close(derivative/(4*step*step*z),both[1][2],3e-8,"mixed log-tilt read");
    }
}

Staples staples(const Lattice& box,const Field& f,int t) {
    Staples h{};
    for (int x=0;x<V;++x) for (int d=0;d<3;++d) h[x][d]=box.edge_staple(f,edge(t,x,d));
    return h;
}

void run() {
    moments();
    Random rng(83096593);
    Lattice box(L,N,true);
    auto f=box.initialize(rng,true),g=f;
    std::vector<Q> change(N*V);
    for (Q& k:change) k=rng.haar();
    for (int t=0;t<N;++t) for (int x=0;x<V;++x) for (int d=0;d<4;++d) {
        int s=site(t,x),target=d?site(t,next(x,d-1)):site(t+1,x);
        g[4*s+d]=mul(mul(change[s],f[4*s+d]),inverse(change[target]));
    }
    auto base=measure_slice(box,f,17,true,true),same=measure_slice(box,g,17,true,true);
    auto m=read(box,f,17,1);
    for (int n=0;n<3;++n) {
        close(m[n],base.words[n][0],2e-13,"six-cube normalized magnetic wave");
        for (int j=0;j<3;++j) close(base.words[n][j],same.words[n][j],2e-12,"gauge-transformed word");
        for (int z=0;z<L;++z) for (int j=0;j<3;++j)
            close(base.plane[n][z][j],same.plane[n][z][j],2e-12,"gauge-transformed plane");
    }
    int start=2*shifts[2]+3*shifts[1],x=start;
    auto h=staples(box,f,17);
    const double previous=pair_value(f,h,17,x,0,2);
    for (int k=0;k<L;++k,x=next(x,0)) for (int y:{x,next(x,2)}) f[edge(17,y,0)]=rng.haar();
    auto h2=staples(box,f,17);
    close(previous,pair_value(f,h2,17,start,0,2),1e-12,"conditioned reader retains removed links");
    for (int trial=0;trial<16;++trial) {
        Q left=identity,right=identity;
        Matrix product{};
        for (int i=0;i<L;++i) {
            auto a=rng.haar(),b=rng.haar();
            left=mul(left,a);right=mul(right,b);
            auto map=cell::rotation(cell::outer(a,b));
            product=i?cell::multiply(product,map):map;
        }
        close(cell::trace(product),left[0]*right[0],1e-14,"real tensor winding product");
    }
    auto flat=box.initialize(rng,false);
    for (int x0=0;x0<V;++x0) if (x0%L==0 && x0/(L*L)==2) flat[edge(0,x0,0)]=Q{-1,0,0,0};
    auto hol=measure_slice(box,flat,0,false,true);
    close(hol.plane[2][1][1],-2*L,0,"far layout");
    close(hol.plane[2][0][1],0,0,"near layout");
    close(hol.plane[2][0][0],0,0,"old winding");
    std::cout<<"Cell Haar quadrature, mixed derivative, raw real tensor traces, gauge, exterior, geometry and normalization verified.\n";
}
}
