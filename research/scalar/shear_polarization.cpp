// Equal-polarization clover stress on the original periodic SU(2) field.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <fstream>
#include <iomanip>

struct Polarizations {
    int l,n,v;
    std::vector<std::array<int,8>> neighbor;
    Polarizations(int length,int period):l(length),n(period),v(l*l*l),neighbor(v*n) {
        for(int s=0;s<v*n;++s) for(int a=0;a<4;++a) {
            int stride=a==0?v:a==1?1:a==2?l:l*l, extent=a==0?n:l, pos=s/stride%extent;
            neighbor[s][a]=s+stride*(pos==extent-1?1-extent:1);
            neighbor[s][4+a]=s+stride*(pos==0?extent-1:-1);
        }
    }
    using Signal=std::vector<std::array<double,6>>;
    Signal read(const boundary::Field& f) const {
        Signal out(n);
        // Each leaf appears once for each choice of its base corner.
        for(int s=0;s<v*n;++s) {
            Q F[4][4]{};
            for(int a=0;a<4;++a) for(int b=a+1;b<4;++b) {
                int dirs[]={a,b,a+4,b+4};
                for(int start=0;start<4;++start) {
                    int p=s;
                    Q h=identity;
                    for(int k=0;k<4;++k) {
                        int d=dirs[(start+k)%4],end=neighbor[p][d];
                        h=mul(h,d<4?f[4*p+d]:inverse(f[4*end+(d-4)]));
                        p=end;
                    }
                    for(int c=1;c<4;++c) F[a][b][c]+=h[c]/4;
                }
                for(int c=1;c<4;++c) F[b][a][c]=-F[a][b][c];
            }
            for(int i=1;i<=3;++i) {
                int j=i%3+1;
                double diag=0,off=0;
                for(int a=0;a<4;++a) {
                    diag+=dot(F[i][a],F[i][a])-dot(F[j][a],F[j][a]);
                    off+=2*dot(F[i][a],F[j][a]);
                }
                out[s/v][i-1]+=diag/v;
                out[s/v][i+2]+=off/v;
            }
        }
        return out;
    }
    void correlations(const Signal& val,int offset,bool separated) const {
        for(int k=1;k<=n/2;++k) for(int ch=0;ch<2;++ch) {
            int count=0;
            double sum=0;
            for(int t=0;t<n;++t) {
                int u=(t+k)%n;
                int a=(t-offset+n)%n,b=(u-offset+n)%n;
                if(separated && (a/(n/2)==b/(n/2) || a%(n/2)==0 || b%(n/2)==0)) continue;
                for(int i=0;i<3;++i) sum+=val[t][3*ch+i]*val[u][3*ch+i];
                ++count;
            }
            std::cout<<' '<<(count?v*sum/(3*count):0.);
        }
    }
};

int main(int argc,char** argv) {
    std::cout<<std::setprecision(17);
    if(argc==3 && std::string(argv[1])=="field") {
        Polarizations obs(12,6);
        boundary::Field f(4*obs.n*obs.v);
        std::ifstream input(argv[2],std::ios::binary);
        for(auto& q:f) {
            std::array<float,4> raw;
            if(!input.read(reinterpret_cast<char*>(raw.data()),sizeof(raw))) return 1;
            for(int j=0;j<4;++j) q[j]=raw[j];
            double norm=std::sqrt(dot(q,q));
            if(std::abs(norm-1.)>2e-6) return 2;
            for(double& x:q) x/=norm;
        }
        if(input.peek()!=EOF) return 3;
        obs.correlations(obs.read(f),0,false);
        std::cout<<'\n';
        return 0;
    }
    if(argc!=8) return 4;
    int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),inner=std::stoi(argv[5]);
    auto seed=std::stoull(argv[6]);
    int period=std::stoi(argv[7]);
    if(period!=12 && period!=24 && period!=48) return 5;
    Polarizations obs(4,period);
    boundary::Lattice box(obs.l,obs.n,true);
    Random rng(seed+1000003ULL*chain),first(seed+97837ULL+1900283ULL*chain),
           second(seed+91827364573ULL+2129929ULL*chain);
    auto field=box.initialize(rng,chain%2!=0);
    constexpr double beta=2.299188;
    for(int k=0;k<warm;++k) box.sweep(field,beta,rng);
    for(int f=0;f<frames;++f) {
        for(int k=0;k<stride;++k) box.sweep(field,beta,rng);
        obs.correlations(obs.read(field),0,false);
        int half=obs.n/2,offset=(f+chain)%half;
        auto sample=field;
        Polarizations::Signal averages(obs.n);
        for(int k=0;k<inner;++k) {
            for(int t=0;t<obs.n;++t) {
                int pos=(t-offset+obs.n)%obs.n;
                auto& stream=pos<half?first:second;
                for(int s=t*obs.v;s<(t+1)*obs.v;++s)
                    for(int d=0;d<4;++d) if(d==0 || pos%half!=0)
                        box.update_edge(sample,4*s+d,beta,stream);
            }
            auto row=obs.read(sample);
            for(int t=0;t<obs.n;++t) for(int i=0;i<6;++i) averages[t][i]+=row[t][i]/inner;
        }
        obs.correlations(averages,offset,true);
        std::cout<<'\n';
    }
}
