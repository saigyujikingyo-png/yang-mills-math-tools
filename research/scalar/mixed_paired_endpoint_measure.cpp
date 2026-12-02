// Ordinary periodic Wilson circles. Only spatial boundary links are held in the bridge updates.
#define main endpoint_slab_library_main
#include "../slabs/heatbath.cpp"
#undef main

namespace endpoint_measure {
using Field = std::vector<Q>;
struct Slice {
    double raw = 0, smooth = 0;
    std::array<double, 3> winding{};
    std::vector<double> local;
};

class Geometry {
    int m, tsize, l, v, h, half, arms, smearing;
    std::vector<std::array<int, 3>> forward, back;

    static double face(const Q& a, const Q& b, const Q& c, const Q& d) {
        return dot(mul(a,b),mul(c,d));
    }
    double plaquette(const Field& u, int t, int x, int i, int j) const {
        int s=t*v+x, si=i==0 ? (t+1)%tsize*v+x : t*v+forward[x][i-1];
        int sj=t*v+forward[x][j-1];
        return face(u[4*s+i], u[4*si+j], u[4*s+j], u[4*sj+i]);
    }
    void smear(Field& a) const {
        Field next(a.size());
        for(int k=0;k<smearing;++k) {
            for(int x=0;x<v;++x) for(int i=0;i<3;++i) {
                Q sum=a[3*x+i];
                for(double& e:sum) e*=4;
                for(int j=0;j<3;++j) if(j!=i) {
                    int xj=forward[x][j],xi=forward[x][i],xm=back[x][j];
                    Q p=mul(mul(a[3*x+j],a[3*xj+i]),inverse(a[3*xi+j]));
                    Q n=mul(mul(inverse(a[3*xm+j]),a[3*xm+i]),a[3*forward[xm][i]+j]);
                    for(int d=0;d<4;++d) sum[d]+=p[d]+n[d];
                }
                next[3*x+i]=dot(sum,sum)>0 ? normalized(sum) : a[3*x+i];
            }
            a.swap(next);
        }
    }
    void measure_plaquettes(const Field& a, std::vector<double>& local) const {
        for(int x=0;x<v;++x) {
            double sum=0;
            for(int i=0;i<3;++i) for(int j=i+1;j<3;++j)
                sum+=face(a[3*x+i],a[3*forward[x][i]+j],a[3*x+j],a[3*forward[x][j]+i]);
            local[x]=sum/3;
        }
    }
    static double average(const std::vector<double>& a) {
        double total=0;
        for(double e:a) total+=e;
        return total/a.size();
    }
public:
    Geometry(int scale,int period):m(scale),tsize(period),l(2*m),v(l*l*l),h(m/6),half(m/2),
        arms(period/(m/2)),smearing(2*h*h),forward(v),back(v) {
        if(m<6 || m%6 || (period!=m && period!=2*m))
            throw std::invalid_argument("m divided by six, and a period m or 2m, required");
        for(int x=0;x<v;++x) for(int i=0,d=1;i<3;++i,d*=l) {
            int z=(x/d)%l;
            forward[x][i]=x+d*(z+1==l ? 1-l:1);
            back[x][i]=x+d*(z==0 ? l-1:-1);
        }
    }
    Slice endpoint(const Field& u,int t) const {
        Slice out;
        Field a(3*v);
        for(int x=0;x<v;++x) for(int i=0;i<3;++i) a[3*x+i]=u[4*(t*v+x)+1+i];
        out.local.resize(v);
        measure_plaquettes(a,out.local);
        out.raw=average(out.local);
        smear(a);
        measure_plaquettes(a,out.local);
        out.smooth=average(out.local);
        for(double& e:out.local) e-=out.smooth;
        for(int i=0,d=1;i<3;++i,d*=l) for(int x=0;x<v;++x) if((x/d)%l==0) {
            Q line=identity;
            int y=x;
            for(int k=0;k<l;++k,y=forward[y][i]) line=mul(line,a[3*y+i]);
            out.winding[i]+=line[0]/(l*l);
        }
        return out;
    }
    double middle(const Field& u,int origin) const {
        double sum=0;
        for(int k=0;k<=h;++k) {
            int t=(origin+h+k)%tsize;
            double weight=k==0 || k==h ? .5:1.;
            for(int x=0;x<v;++x) for(int i=1;i<=3;++i) {
                if(k<h) sum+=plaquette(u,t,x,0,i);
                for(int j=i+1;j<=3;++j) sum+=weight*plaquette(u,t,x,i,j);
            }
        }
        return sum/(6*h*v);
    }
    void check() const {
        Random rng(19832765);
        Slab box(l,tsize,0,rng,true,true);
        auto u=box.snapshot();
        double all=0;
        for(int j=0;j<tsize;++j) all+=middle(u,j)/tsize;
        const double error=std::abs(all-(1-box.action()/(6*v*tsize)));
        if(error>1e-11) throw std::runtime_error("action");
        auto base=endpoint(u,0);
        std::vector<Q> gauge(v);
        for(auto& g:gauge) g=rng.haar();
        for(int x=0;x<v;++x) for(int i=0;i<3;++i) {
            auto& q=u[4*x+1+i];
            q=mul(mul(gauge[x],q),inverse(gauge[forward[x][i]]));
            if(i==0 && x%l==0) for(double& e:q) e=-e;
        }
        auto rotated=endpoint(u,0);
        if(std::abs(base.raw-rotated.raw)+std::abs(base.smooth-rotated.smooth)>1e-12)
            throw std::runtime_error("slice gauge/center invariance");
        for(int x=0;x<v;++x) if(std::abs(base.local[x]-rotated.local[x])>1e-12)
            throw std::runtime_error("local scalar");
        for(int i=0;i<3;++i) if(std::abs(rotated.winding[i]-(i==0?-1:1)*base.winding[i])>1e-12)
            throw std::runtime_error("spatial winding");
        auto before=box.snapshot();
        box.sweep(2.3,rng,1,half);
        auto after=box.snapshot();
        int fixed=0,touched=0;
        for(int t=0;t<tsize;++t) for(int x=0;x<v;++x) for(int i=0;i<4;++i) {
            int j=4*(t*v+x)+i;
            if(i>0 && t%half==1) {
                if(before[j]!=after[j]) throw std::runtime_error("frozen link moved");
                ++fixed;
            } else {
                if(before[j]==after[j]) throw std::runtime_error("dynamic link missed");
                ++touched;
            }
        }
        std::cout<<"m="<<m<<" circle="<<tsize<<" action_error="<<error
                 <<" frozen="<<fixed<<" dynamic="<<touched<<"\n";
    }
    void sample(int chain,int warm,int count,int depth,int stride,double beta,int target) const {
        uint64_t seed=2281447742301ULL+420970147ULL*target+5122309ULL*tsize+50789ULL*chain;
        Random outer(seed),inner(seed+143782812901ULL),origins(seed+338551980743ULL);
        Slab box(l,tsize,0,outer,chain%2,true);
        for(int n=0;n<warm;++n) box.sweep(beta,outer);
        std::cout<<std::setprecision(14)<<"# draw arc origin first middle rawA rawB smoothA smoothB localCross wxA wyA wzA wxB wyB wzB\n";
        for(int n=0;n<count;++n) {
            for(int k=0;k<stride;++k) box.sweep(beta,outer);
            int o=int(origins.uniform()*half);
            auto state=box.snapshot();
            std::vector<Slice> slices;
            std::vector<double> first(arms),sum(arms);
            for(int j=0;j<arms;++j) slices.push_back(endpoint(state,(o+j*half)%tsize));
            for(int k=0;k<depth;++k) {
                if(k) {box.sweep(beta,inner,o,half);state=box.snapshot();}
                for(int j=0;j<arms;++j) {
                    double f=middle(state,o+j*half);
                    if(!k) first[j]=f;
                    sum[j]+=f;
                }
            }
            for(int j=0;j<arms;++j) {
                const auto& a=slices[j];const auto& b=slices[(j+1)%arms];
                double cross=0;
                for(int x=0;x<v;++x) cross+=a.local[x]*b.local[x];
                std::cout<<n<<" "<<j<<" "<<o<<" "<<first[j]<<" "<<sum[j]/depth<<" "<<a.raw<<" "<<b.raw
                         <<" "<<a.smooth<<" "<<b.smooth<<" "<<cross/v;
                for(double e:a.winding) std::cout<<" "<<e;
                for(double e:b.winding) std::cout<<" "<<e;
                std::cout<<"\n";
            }
        }
    }
};
}

#ifndef ENDPOINT_MEASURE_NO_MAIN
int main(int argc,char** argv) {
    if(argc==4 && std::string(argv[1])=="check") {
        endpoint_measure::Geometry(std::stoi(argv[2]),std::stoi(argv[3])).check();return 0;
    }
    if(argc!=10) return 2;
    endpoint_measure::Geometry g(std::stoi(argv[1]),std::stoi(argv[2]));
    g.sample(std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6]),
             std::stoi(argv[7]),std::stod(argv[8]),std::stoi(argv[9]));
}
#endif
