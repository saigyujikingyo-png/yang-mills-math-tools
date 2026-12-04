// A coupled pair of parallel SU(2) links, transported into the same frame.
namespace cell {
using Matrix = std::array<Q,4>;
using namespace denominator;
constexpr int terms = 20;
constexpr double sign[4][4] = {
    {1,1,1,1}, {1,-1,1,-1}, {1,-1,-1,1}, {1,1,-1,-1}
};

Matrix multiply(const Matrix& a, const Matrix& b) {
    Matrix c{};
    for (int i=0; i<4; ++i) for (int j=0; j<4; ++j)
        for (int k=0; k<4; ++k) c[i][j]+=a[i][k]*b[k][j];
    return c;
}

double trace(const Matrix& x) {
    return (x[0][0]+x[1][1]+x[2][2]+x[3][3])/4;
}

Matrix rotation(const Matrix& uv) {
    // x -> u x v*, linear in each link, in the real quaternion basis.
    Matrix m{};
    for (int row=0; row<4; ++row) for (int col=0; col<4; ++col) {
        for (int j=0; j<4; ++j) {
            int i=row^col^j;
            m[row][col]+=sign[i][col]*sign[i^col][j]*(j?-1:1)*uv[i][j];
        }
    }
    return m;
}

Matrix outer(const Q& u,const Q& v) {
    Matrix m{};
    for (int i=0; i<4; ++i) for (int j=0; j<4; ++j) m[i][j]=u[i]*v[j];
    return m;
}

struct Pole {
    Q axis;
    double length;
    Factors g;
    explicit Pole(const Q& source):axis(identity),length(std::sqrt(dot(source,source))) {
        if (length) for (int k=0;k<4;++k) axis[k]=source[k]/length;
        if (length<.001) {
            auto exact=ratios(length);
            std::copy_n(exact.begin(),g.size(),g.begin());
        } else {
            g=bessel.at(length);
        }
    }
    double angular(int j) const {
        return length ? g[j]/length : (j==1?.25:0);
    }
};

Matrix mixed(const Q& p,const Q& q) {
    Pole x(p), y(q);
    const Q& a=x.axis;
    const Q& b=y.axis;
    const double c=std::clamp(dot(a,b),-1.,1.);
    // U, U' and U'' use the same three-term character recurrence.
    double u=1, du=0, ddu=0, old=0, dold=0, ddold=0;
    double z=1, ab=x.g[1]*y.g[1], ae=0, db=0, de=0, cross=0;
    for (int j=1;j<=terms;++j) {
        double next=2*c*u-old, dnext=2*u+2*c*du-dold;
        double ddnext=4*du+2*c*ddu-ddold;
        old=u; u=next; dold=du; du=dnext; ddold=ddu; ddu=ddnext;
        const double weight=bessel.coefficient[j], gx=x.g[j], gy=y.g[j];
        const double ax=x.angular(j), ay=y.angular(j);
        const double dx=x.g[j+1]+j*ax, dy=y.g[j+1]+j*ay;
        z+=weight*u*gx*gy;
        ab+=weight*u*dx*dy;
        ae+=weight*du*dx*ay;
        db+=weight*du*ax*dy;
        de+=weight*ddu*ax*ay;
        cross+=weight*du*ax*ay;
    }
    if (!(z>.009)) throw std::runtime_error("two-link normalizer");
    Matrix m{};
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) {
        const double d=b[i]-c*a[i], e=a[j]-c*b[j];
        m[i][j]=(ab*a[i]*b[j]+ae*a[i]*e+db*d*b[j]+de*d*e+
                 cross*((i==j)-a[i]*a[j]-b[i]*b[j]+c*a[i]*b[j]))/z;
    }
    return m;
}

Matrix link_pair(const Q& u,const Q& v,const Q& hu,const Q& hv,const Q& left,const Q& right) {
    // v' = left v right*, so the retained plaquette is u.v'.
    const Q common=mul(mul(left,v),inverse(right));
    const Q moved=mul(mul(left,hv),inverse(right));
    Q p{},q{};
    for (int i=0;i<4;++i) {
        p[i]=beta*(hu[i]-common[i]);
        q[i]=beta*(moved[i]-u[i]);
    }
    Matrix uv=mixed(p,q);
    for (Q& row:uv) row=mul(mul(inverse(left),row),right);
    return rotation(uv);
}
}
