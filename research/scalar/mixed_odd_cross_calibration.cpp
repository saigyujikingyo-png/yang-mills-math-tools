// Extra numerical geometry checks. The Python builder includes this after the
// original seam class, in the isolated 10 -> 12 driver.
namespace cross_check {
using seam::Field;
using Shift = std::array<int,3>;
constexpr int side = 5;
constexpr int vol = side*side*side;
constexpr int sites = side*vol;

int site_at(Shift xyz) {
    for(int& n:xyz) n = (n % side + side) % side;
    return xyz[0] + side*xyz[1] + side*side*xyz[2];
}
Shift coords(int x) { return {x%side,(x/side)%side,(x/(side*side))%side}; }
int move(int x,Shift s) {
    auto p=coords(x);
    for(int i=0;i<3;++i) p[i]+=s[i];
    return site_at(p);
}
Shift elementary(int i,int n=1) { Shift d{};d[i]=n;return d; }
int edge(int tx,int d) { return 2*(4*tx+d); }
int head(int tx,int d,Shift gluing) {
    const int t=tx/vol,x=tx%vol;
    if(d>0) return t*vol+move(x,elementary(d-1));
    return t+1<side ? tx+vol : move(x,gluing);
}
double four_link_action(const Field& f,Shift gluing) {
    double sum=0;
    for(int tx=0;tx<sites;++tx) for(int a=0;a<4;++a) for(int b=a+1;b<4;++b) {
        Q p=mul(f[edge(tx,a)],f[edge(head(tx,a,gluing),b)]);
        Q q=mul(f[edge(tx,b)],f[edge(head(tx,b,gluing),a)]);
        sum+=dot(p,q);
    }
    return sum;
}
Field extend(const Field& f,Shift base,int axis,int sign) {
    Field out=f;
    for(int x=0;x<vol;++x) {
        int tx=sites-vol+x;
        Q q=f[edge(tx,0)];
        int y=move(x,base);
        for(int j=0;j<2;++j) {
            int next=move(y,elementary(axis,sign));
            Q s=sign>0 ? f[edge(y,axis+1)] : inverse(f[edge(next,axis+1)]);
            q=mul(q,s);
            y=next;
        }
        seam::put(out,edge(tx,0),q);
    }
    return out;
}
Field gauge(const Field& f,Shift gluing,const std::vector<Q>& v) {
    Field out=f;
    for(int tx=0;tx<sites;++tx) for(int d=0;d<4;++d)
        seam::put(out,edge(tx,d),mul(mul(v[tx],f[edge(tx,d)]),inverse(v[head(tx,d,gluing)])));
    return out;
}
Field pull(const Field& f,Shift axes,Shift signs) {
    Field out=f;
    for(int tx=0;tx<sites;++tx) {
        int t=tx/vol;
        auto original=coords(tx%vol);
        Shift mapped{};
        for(int i=0;i<3;++i) mapped[axes[i]]=signs[i]*original[i];
        int y=site_at(mapped);
        seam::put(out,edge(tx,0),f[edge(t*vol+y,0)]);
        for(int i=0;i<3;++i) {
            int d=axes[i];
            Q s=signs[i]>0 ? f[edge(t*vol+y,d+1)] :
                inverse(f[edge(t*vol+move(y,elementary(d,-1)),d+1)]);
            seam::put(out,edge(tx,i+1),s);
        }
    }
    return out;
}
double component_error(const Field& a,const Field& b) {
    double m=0;
    for(size_t i=0;i<a.size();++i) for(int k=0;k<4;++k)
        m=std::max(m,std::abs(a[i][k]-b[i][k]));
    return m;
}

int run() {
    Random rng(286713947);
    seam::Geometry geom(side,side,1,2);
    geom.check(rng); // Perturb every one of the 2500 physical links.
    const Shift ten{1,0,0},twelve{1,2,0},reflected{1,-2,0};
    const Shift swap_base{0,1,0},swapped{2,1,0};
    const Shift identity_axes{0,1,2},swap_axes{1,0,2},positive{1,1,1},flip_y{1,-1,1};
    double endpoints=0,reflections=0,permutations=0,gauges=0,links=0;
    for(int draw=0;draw<5;++draw) {
        Field base=geom.initial(true,rng);
        Field top=extend(base,ten,1,1);
        double a=four_link_action(base,ten),b=four_link_action(top,twelve);
        endpoints=std::max({endpoints,std::abs(a-geom.action(base,0)),std::abs(b-geom.action(base,1)),
                            std::abs((.63*a+.37*b)-geom.action(base,.37))});
        Field rb=pull(base,identity_axes,flip_y),rs=extend(rb,ten,1,-1);
        reflections=std::max({reflections,std::abs(a-four_link_action(rb,ten)),
                               std::abs(b-four_link_action(rs,reflected))});
        links=std::max(links,component_error(rs,pull(top,identity_axes,flip_y)));
        Field sb=pull(base,swap_axes,positive),ss=extend(sb,swap_base,0,1);
        permutations=std::max({permutations,std::abs(a-four_link_action(sb,swap_base)),
                               std::abs(b-four_link_action(ss,swapped))});
        links=std::max(links,component_error(ss,pull(top,swap_axes,positive)));
        std::vector<Q> v(sites);
        for(Q& q:v) q=rng.haar();
        Field gb=gauge(base,ten,v),gt=gauge(top,twelve,v);
        gauges=std::max({gauges,std::abs(a-four_link_action(gb,ten)),
                         std::abs(b-four_link_action(gt,twelve)),
                         std::abs(geom.action(base,.37)-geom.action(gb,.37)),
                         std::abs(geom.dscore(base,2.299188)-geom.dscore(gb,2.299188))});
        links=std::max(links,component_error(gt,extend(gb,ten,1,1)));
    }
    if(std::max({endpoints,reflections,permutations,gauges,links})>2e-9)
        throw std::runtime_error("10 -> 12 independently oriented torus failed");
    std::cout<<std::setprecision(16)<<"{\"draws\":5,\"seed\":286713947,\"staples_checked\":2500"
             <<",\"two_endpoints_and_interpolation\":"<<endpoints<<",\"y_reflection\":"<<reflections
             <<",\"xy_exchange\":"<<permutations<<",\"gauge_actions_and_score\":"<<gauges
             <<",\"commuting_link_maps\":"<<links<<"}\n";
    return 0;
}
} // namespace cross_check
