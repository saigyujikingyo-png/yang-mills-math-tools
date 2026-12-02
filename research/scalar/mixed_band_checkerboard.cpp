// Exact conditional moments of the raw-center Wilson integration-by-parts field.
#define YM_BAND_CURRENT_LIBRARY
#include "mixed_band_current.cpp"

namespace checker {
constexpr int L=6,V=L*L*L,N=6;
constexpr double beta=2.510363;
using band::Vec;
using slice::Fields;
using Row=std::array<double,12>;
constexpr const char* columns="F2 var_lower_even var_both_even var_both_odd quarter_color_diff2 lower_even_mean2 both_even_mean2 both_odd_mean2 symmetric_mean2 raw_mean symmetric_mean var_lower_odd";
void plus(Q& a,const Q& b,double scale=1.) {for(int j=0;j<4;++j)a[j]+=scale*b[j];}
Q tang(const Vec& v,const Q& q){return mul({0.,v[0],v[1],v[2]},q);}
int edge(int a,int mu){return 2*(4*a+mu);}
int mod(int x,int n){return slice::mod(x,n);}
int spatial(int a,int mu,int d) {
    int step=mu==1?1:mu==2?L:L*L;
    int x=a/step%L;return a+(mod(x+d,L)-x)*step;
}
int color(int r){return (r%L+r/L%L+r/(L*L))%2;}
// I2(x)/(x I1(x)); the positive backward fraction also covers x=0.
double transverse(double x) {
    double tail=0.,xx=x*x;
    for(int n=27;n>=3;--n)tail=xx/(2.*n+tail);
    return 1./(4.+tail);
}
struct Cell { Q staple{},linear{}; };
struct Term {
    Q axis=identity;
    double k=0.,old=0.,mean=0.,variance=0.;
};
Term moments(const Cell& cell,const Q& old) {
    Term t;
    double norm=std::sqrt(dot(cell.staple,cell.staple));
    if(norm>0){t.axis=cell.staple;for(auto& x:t.axis)x/=norm;}
    t.k=beta*norm;
    double tau=transverse(t.k),rho=t.k*tau,par=dot(cell.linear,t.axis);
    const double parallel=1.-3.*tau-rho*rho;
    t.old=dot(cell.linear,old);t.mean=rho*par;
    t.variance=tau*dot(cell.linear,cell.linear)+(parallel-tau)*par*par;
    if(t.variance < -1e-14)throw std::logic_error("negative vMF variance");
    return t;
}
struct Partial {
    double bare=0.,q=0.,constant=0.;
    std::array<std::array<Cell,V>,2> cell{};
    std::array<std::array<Term,V>,2> term{};
    std::array<int,2> levels{};
    std::array<Vec,3*V> v{};
    Row row{};
};
class Observer {
    int kind;
    std::vector<slice::Corner> corners;
    std::array<int,V*N> above{};
    std::vector<band::Face> rings,magnetic;
    band::Face square(int a,int mu,int nu,int side) const {
        band::Face p;
        int site=a;
        for(int leg=0;leg<4;++leg)for(int i=0;i<side;++i) {
            int dir=leg%2?nu:mu,sign=leg<2?1:-1;
            int b=spatial(site,dir,sign);
            p.edge[p.size++]=edge(sign>0?site:b,dir)+(sign<0);site=b;
        }
        if(site!=a)throw std::logic_error("open loop");
        return p;
    }
public:
    explicit Observer(int seam):kind(seam),rings(3*N*V),magnetic(3*N*V) {
        for(int a=0;a<V*N;++a) {
            above[a]=a/V+1<N?a+V:spatial(spatial(a%V,1,2*(kind>=1)),2,2*(kind==2));
            int p=0;
            for(int mu=1;mu<=3;++mu)for(int nu=mu+1;nu<=3;++nu,++p){
                rings[3*a+p]=square(a,mu,nu,2);magnetic[3*a+p]=square(a,mu,nu,1);
            }
        }
        for(int d=0;d<4;++d)for(int e=0;e<4;++e)for(int sw=0;sw<2;++sw)for(int sx:{-1,1})for(int sy:{-1,1}){
            auto rotate=[=](int x,int y){return sw?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y};};
            auto shift=rotate(e%2-d%2,e/2-d/2);
            if(shift[0]!=(kind>=1)||shift[1]!=(kind==2))continue;
            slice::Corner c{d==0||d==3?1:-1,e==0||e==3?1:-1,{},{}};
            for(int i=0;i<4;++i){auto xy=rotate(i%2-d%2,i/2-d/2);c.x[i]=xy[0];c.y[i]=xy[1];}
            corners.push_back(c);
        }
        if(corners.size()!=size_t(32>>kind))throw std::logic_error("corner count");
    }
    int labels() const {return int(corners.size());}
    Partial observe(const Fields& f,const Fields& ape,int origin,int label) const {
        Partial a;int center=(origin+3)%N,wrap=(origin+3)/N;
        const auto& c=corners[label];
        std::array<double,3*V> reference{};
        for(int r=0;r<V;++r)for(int p=0;p<3;++p) {
            const auto& ring=rings[3*(origin*V+r)+p];
            Q w=identity;for(int j=0;j<8;++j)w=mul(w,ape[ring.edge[j]]);
            reference[3*r+p]=w[0];
        }
        for(int r=0;r<V;++r)for(int p=0;p<3;++p) {
            double weights=0.;
            for(int j=0;j<4;++j) {
                int rr=spatial(spatial(r,1,2*(c.x[j]-wrap*(kind>=1))),2,2*(c.y[j]-wrap*(kind==2)));
                weights+=(j==0||j==3?1:-1)*reference[3*rr+p];
            }
            weights/=3.*V;
            a.q+=weights*band::evaluate(rings[3*(center*V+r)+p],f,[&](int e,const Vec& d,int){
                band::add(a.v[3*(e/4%V)+e%4-1],d,weights);
            });
        }
        a.constant=24.*a.q;
        for(int r=0;r<V;++r)for(int p=0;p<3;++p)
            band::evaluate(magnetic[3*(center*V+r)+p],f,[&](int e,const Vec& d,int){
                a.constant-=beta*band::inner(d,a.v[3*(e/4%V)+e%4-1]);
            });
        a.levels={mod(center-1,N),center};
        std::array<std::array<double,2>,2> actual{},delta{},var{};
        for(int side=0;side<2;++side) {
            int t=a.levels[side];
            for(int r=0;r<V;++r)for(int mu=1;mu<=3;++mu) {
                int x=t*V+r,y=spatial(x,mu,1),top=above[x],rr=y%V;
                if(color(r)==color(rr))throw std::logic_error("interacting selected time links");
                const Q& left=f[edge(x,0)];const Q& right=f[edge(y,0)];
                Q high=f[edge(top,mu)],low=f[edge(x,mu)];
                auto accumulate=[&](Q& from,Q& to,double scale) {
                    plus(from,mul(mul(low,right),inverse(high)),scale);
                    plus(to,mul(mul(inverse(low),left),high),scale);
                };
                accumulate(a.cell[side][r].staple,a.cell[side][rr].staple,1.);
                if(side==0)high=tang(a.v[3*(top%V)+mu-1],high);
                else low=tang(a.v[3*r+mu-1],low);
                accumulate(a.cell[side][r].linear,a.cell[side][rr].linear,-beta);
            }
            for(int r=0;r<V;++r) {
                auto& b=a.term[side][r];
                b=moments(a.cell[side][r],f[edge(t*V+r,0)]);
                int col=color(r);
                actual[side][col]+=b.old;delta[side][col]+=b.mean-b.old;
                var[side][col]+=b.variance;
            }
            if(std::abs(actual[side][0]-actual[side][1])>1e-10)throw std::logic_error("two plate sums disagree");
        }
        a.bare=a.constant+actual[0][0]+actual[1][0];
        double lower=a.bare+delta[0][0],even=lower+delta[1][0];
        double odd=a.bare+delta[0][1]+delta[1][1],sym=.5*(even+odd);
        a.row={a.bare*a.bare,var[0][0],var[0][0]+var[1][0],var[0][1]+var[1][1],
               .25*(even-odd)*(even-odd),lower*lower,even*even,odd*odd,sym*sym,a.bare,sym,var[0][1]};
        return a;
    }
    void check(Random& rng) const {
        slice::Box box(L,N,2,kind);smeared::SpatialAPE sm(L,N);
        auto f=box.initial(rng,true),ape=sm.apply(f,4);band::Observer previous(L,N,2,kind);
        auto equal=[](double a,double b,double tol){if(std::abs(a-b)>tol)throw std::runtime_error("checkerboard self-test");};
        for(double k:{0.,.0001,.1,1.,7.,15.1}) {
            if(k>0)equal(k*transverse(k),std::cyl_bessel_i(2.,k)/std::cyl_bessel_i(1.,k),4e-14);
            else equal(transverse(k),.25,1e-15);
        }
        double trace=0.;
        for(int o=0;o<N;++o)for(int lab=0;lab<labels();++lab)trace+=observe(f,ape,o,lab).row[0];
        equal(trace/(N*labels()),previous.measure(f,ape,beta)[3],2e-11);
        int origin=3,lab=labels()/3,mid=(origin+3)%N;
        auto a=observe(f,ape,origin,lab);
        auto moved=[&](double h){
            Fields g=f;
            for(int r=0;r<V;++r)for(int mu=1;mu<=3;++mu) {
                const auto& v=a.v[3*r+mu-1];double norm=std::sqrt(band::inner(v,v));
                if(norm==0)continue;double sc=std::sin(h*norm)/norm;
                int e=edge(mid*V+r,mu);slice::put(g,e,mul({std::cos(h*norm),sc*v[0],sc*v[1],sc*v[2]},f[e]));
            }
            return box.action(g);
        };
        double step=.001,deriv=(moved(-2*step)-8*moved(-step)+8*moved(step)-moved(2*step))/(12*step);
        equal(a.bare,24.*a.q-beta*deriv,4e-8);
        std::array<double,3> summed{};int samples=4096;
        double saved=0.,expected=0.,variance=0.;
        for(int side=0;side<2;++side)for(int r=0;r<V;++r)if(color(r)==0){
            auto& v=a.term[side][r];saved+=v.old;expected+=v.mean;variance+=v.variance;
        }
        for(int rep=0;rep<samples;++rep) {
            double raw=a.bare-saved;Fields changed;if(rep<3)changed=f;
            for(int side=0;side<2;++side)for(int r=0;r<V;++r)if(color(r)==0){
                auto& v=a.term[side][r];Q draw=mul(v.axis,rng.central(v.k));
                raw+=dot(a.cell[side][r].linear,draw);
                if(rep<3)slice::put(changed,edge(a.levels[side]*V+r,0),draw);
            }
            if(rep<3) {
                equal(raw,observe(changed,ape,origin,lab).bare,2e-12);
                double dAction=0.;
                for(int side=0;side<2;++side)for(int r=0;r<V;++r)if(color(r)==0) {
                    int e=edge(a.levels[side]*V+r,0);
                    dAction+=dot(a.cell[side][r].staple,changed[e])-dot(a.cell[side][r].staple,f[e]);
                }
                equal(box.action(changed)-box.action(f),dAction,3e-10);
            }
            double x=raw-(a.bare-saved+expected);summed[0]+=x;summed[1]+=x*x;summed[2]+=x*x*x*x;
        }
        equal(summed[0]/samples,0.,6*std::sqrt(variance/samples));
        double se=std::sqrt(std::max(0.,summed[2]/samples-std::pow(summed[1]/samples,2))/samples);
        equal(summed[1]/samples,variance,6*se);
        std::vector<Q> gauge(V*N);for(auto& g:gauge)g=rng.haar();
        Fields g=f;
        for(int x=0;x<V*N;++x)for(int mu=0;mu<4;++mu){
            int y=mu?spatial(x,mu,1):above[x],e=edge(x,mu);
            slice::put(g,e,mul(gauge[x],mul(f[e],inverse(gauge[y]))));
        }
        auto gr=observe(g,sm.apply(g,4),origin,lab).row;
        for(size_t j=0;j<gr.size();++j)equal(gr[j],a.row[j],2e-12);
        // An odd spatial translation interchanges the two conditional integrations.
        for(int x=0;x<V*N;++x)for(int mu=0;mu<4;++mu)slice::put(g,edge(x,mu),f[edge(spatial(x,1,1),mu)]);
        gr=observe(g,sm.apply(g,4),origin,lab).row;
        equal(gr[1],a.row[11],2e-12);equal(gr[2],a.row[3],2e-12);
        equal(gr[6],a.row[7],2e-12);equal(gr[8],a.row[8],2e-12);
        // Crossing the twisted time seam changes the labels' reference offsets.
        for(int x=0;x<V*N;++x)for(int mu=0;mu<4;++mu)slice::put(g,edge(x,mu),f[edge(above[x],mu)]);
        gr=observe(g,sm.apply(g,4),mod(origin-1,N),lab).row;
        for(size_t j=0;j<gr.size();++j)equal(gr[j],a.row[j],2e-12);
    }
};
}

int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="--check"){
        Random rng(710503772467ULL);
        for(int seam=0;seam<3;++seam)checker::Observer(seam).check(rng);
        std::cout<<"Three Wilson seams: full signed orbit baseline, Bessel ratio, central action difference, gauge and two translations, simultaneous link resampling and Wilson action passed.\n";
        return 0;
    }
    bool norm_only=argc==8&&std::string(argv[7])=="--norm";
    if(argc!=7&&!norm_only)throw std::invalid_argument("seam warm count stride block seed [--norm]");
    int seam=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]),block=std::stoi(argv[5]);
    auto seed=std::stoull(argv[6]);if(seam<0||seam>2||warm<0||count<1||stride<1||block<1||count%(stride*block))return 2;
    slice::Box box(6,6,2,seam);smeared::SpatialAPE sm(6,6);checker::Observer obs(seam);
    std::mt19937_64 labels(seed^0xee19a2b315cd67e3ULL);
    std::uniform_int_distribution<int> origin(0,5),corner(0,obs.labels()-1);
    Random rng(seed);auto f=box.initial(rng,seed%2);checker::Row sum{};
    double norm_sum=0.;
    std::cout<<std::setprecision(14)<<"# L 6 N 6 beta 2.510363 seam "<<seam<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<'\n';
    std::cout<<"# sweep "<<(norm_only?"F2 gradient_norm2":checker::columns)<<'\n';
    for(int i=1;i<=warm+count;++i) {
        box.sweep(f,checker::beta,rng);int t=i-warm;if(t<=0||t%stride)continue;
        int o=origin(labels),lab=corner(labels);
        auto obs_value=obs.observe(f,sm.apply(f,4),o,lab);
        auto& got=obs_value.row;
        for(size_t j=0;j<sum.size();++j)sum[j]+=got[j];
        if(norm_only)for(const auto& v:obs_value.v)norm_sum+=band::inner(v,v);
        if(t%(stride*block))continue;
        std::cout<<t;
        if(norm_only)std::cout<<' '<<sum[0]/block<<' '<<norm_sum/block;
        else for(auto x:sum)std::cout<<' '<<x/block;
        sum={};norm_sum=0.;std::cout<<'\n';
    }
}
