// Spatial APE readout of the existing, unmodified positive Wilson heat-bath chain.
#define YM_MIXED_SLICE_LIBRARY
#include "mixed_slice_measure.cpp"

namespace smeared {
using slice::Fields;
using Staple=std::array<int,3>;
using Direction=std::array<Staple,4>;
using Moments=std::array<double,8>; // m,G,v,M for the smoothed loop, then the raw loop

class SpatialAPE {
    int length,period,volume;
    std::vector<Direction> paths;

    int shifted(int a,int mu,int step) const {
        int d=mu==1?1:mu==2?length:length*length;
        int x=(a/d)%length;
        return a+(slice::mod(x+step,length)-x)*d;
    }
    static int link(int a,int mu) {return 2*(4*a+mu);}

    Q staples(const Fields& old,const Direction& paths_for_link) const {
        Q sum{};
        for(const Staple& s:paths_for_link){
            Q p=mul(mul(old[s[0]],old[s[1]]),old[s[2]]);
            for(int k=0;k<4;++k)sum[k]+=p[k];
        }
        return sum;
    }
public:
    SpatialAPE(int l,int n):length(l),period(n),volume(l*l*l),paths(3*n*volume) {
        for(int a=0;a<period*volume;++a)for(int i=1;i<=3;++i){
            int index=0;
            auto& p=paths[3*a+i-1];
            for(int j=1;j<=3;++j)if(j!=i){
                int back=shifted(a,j,-1);
                p[index++]={link(a,j),link(shifted(a,j,1),i),slice::rev(link(shifted(a,i,1),j))};
                p[index++]={slice::rev(link(back,j)),link(back,i),link(shifted(back,i,1),j)};
            }
        }
    }
    Fields apply(const Fields& field,int iterations) const {
        Fields old=field,next=field;
        for(int k=0;k<iterations;++k){
            for(int a=0;a<period*volume;++a)for(int i=1;i<=3;++i){
                const int edge=link(a,i);
                Q source=staples(old,paths[3*a+i-1]);
                // 6U + sum S = 10*(.6U + .1 sum S). Norm >= 2 for unit links.
                for(int j=0;j<4;++j)source[j]+=6.*old[edge][j];
                slice::put(next,edge,normalized(source));
            }
            old.swap(next);
        }
        return old;
    }
    void check(const slice::Box& box,int seam,Random& rng) const {
        const int iterations=length==3?1:4;
        Fields f=box.initial(rng,true),saved=f;
        auto sm=apply(f,iterations);
        auto require=[](bool condition){if(!condition)throw std::runtime_error("spatial APE check failed");};
        auto compare=[&](double x,double y){require(std::abs(x-y)<=2e-9);};
        require(f==saved);
        std::vector<Q> omega(period*volume);
        for(auto& q:omega)q=rng.haar();
        auto endpoint=[&](int a,int mu){
            if(mu)return shifted(a,mu,1);
            if(a+volume<period*volume)return a+volume;
            int x=a%volume;
            for(int k=0;k<length/3;++k){
                if(seam>=1)x=shifted(x,1,1);
                if(seam==2)x=shifted(x,2,1);
            }
            return x;
        };
        auto gauge=[&](const Fields& u){
            Fields g=u;
            for(int a=0;a<period*volume;++a)for(int mu=0;mu<=3;++mu){
                int e=link(a,mu);
                slice::put(g,e,mul(mul(omega[a],u[e]),inverse(omega[endpoint(a,mu)])));
            }
            return g;
        };
        auto gs=apply(gauge(f),iterations),sg=gauge(sm);
        for(int a=0;a<period*volume;++a)for(int i=0;i<=3;++i){
            int e=link(a,i);
            for(int j=0;j<4;++j)compare(gs[e][j],sg[e][j]);
            compare(dot(sm[e],sm[e]),1.);
            require(sm[slice::rev(e)]==inverse(sm[e]));
            if(i==0)require(sm[e]==f[e]);
        }
        auto first=box.measure(sm),second=box.measure(gs);
        for(size_t b=0;b<first.size();++b)for(int j=0;j<slice::COLS;++j)compare(first[b][j],second[b][j]);
        auto magnetic=[&](const Fields& u){
            double v=0.;
            for(int a=0;a<period*volume;++a)for(int i=1;i<=3;++i)for(int j=i+1;j<=3;++j)
                v+=box.halftrace(u,a,i,j,1);
            return v;
        };
        for(int a=0;a<period*volume;a+=std::max(1,period*volume/17))for(int i=1;i<=3;++i){
            int e=link(a,i);
            Q old=f[e],q=rng.haar(),h=staples(f,paths[3*a+i-1]);
            Q projected=h;for(int j=0;j<4;++j)projected[j]+=6.*old[j];
            require(dot(projected,projected)>=4.-2e-10);
            double before=magnetic(f);slice::put(f,e,q);
            compare(magnetic(f)-before,dot(h,q)-dot(h,old));
            slice::put(f,e,old);
        }
        Random chain1(168271),chain2(168271);
        auto a=box.initial(chain1,true),b=box.initial(chain2,true);
        box.sweep(a,2.4,chain1);box.sweep(b,2.4,chain2);
        auto obs=box.measure(apply(a,iterations));require(!obs.empty());
        box.sweep(a,2.4,chain1);box.sweep(b,2.4,chain2);require(a==b);
#ifdef YM_SMEARING_MODE_CHECK
        Fields wave(8*period*volume,identity);
        auto mode=[&](int at){
            return std::cos(2.*std::acos(-1.)*((at%length)+(at/length)%length)/length);
        };
        for(int at=0;at<period*volume;++at){
            double phase=1e-5*mode(at);
            slice::put(wave,link(at,3),Q{std::cos(phase),0.,0.,std::sin(phase)});
        }
        auto filtered=apply(wave,iterations);
        double before=0.,after=0.;
        for(int at=0;at<volume;++at){
            before+=mode(at)*wave[link(at,3)][3];
            after+=mode(at)*filtered[link(at,3)][3];
        }
        double lattice_momentum=2.*std::sin(std::acos(-1.)/length);
        double predicted=std::pow(1.-.2*lattice_momentum*lattice_momentum,iterations);
        compare(after/before,predicted);
        if(seam==0)std::cout<<"L="<<length<<" transverse (1,1,0) amplitude "<<std::setprecision(12)<<after/before<<"\n";
#endif
    }
};

std::array<double,4> read_matched(const slice::Box& box,const Fields& field,int l){
    const auto m=box.measure(field)[l/3];
    const int feature=l==3?0:2, diagonal=feature==0?0:7;
    return {m[feature],m[slice::F+diagonal],m[slice::F+slice::TRI+feature],m[2*slice::F+slice::TRI+diagonal]};
}
}

#ifndef YM_MIXED_APE_LIBRARY
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--check"){
        Random rng(873126945);
        for(int l:{3,6})for(int seam=0;seam<3;++seam){
            slice::Box box(l,l,l/3,seam);
            smeared::SpatialAPE(l,l).check(box,seam,rng);
        }
        std::cout<<"six positive Wilson geometries: four spatial staples, raw trajectory, SU2 normalization and local gauge covariance verified\n";
        return 0;
    }
    if(argc!=11){std::cerr<<"L N beta shift seam warm measured stride block seed\n";return 2;}
    int l=std::stoi(argv[1]),n=std::stoi(argv[2]),s=std::stoi(argv[4]),seam=std::stoi(argv[5]);
    double beta=std::stod(argv[3]);
    int warm=std::stoi(argv[6]),count=std::stoi(argv[7]),stride=std::stoi(argv[8]),block=std::stoi(argv[9]);
    auto seed=std::stoull(argv[10]);
    if((l!=3&&l!=6)||n!=l||s!=l/3||warm<0||count<=0||stride<=0||block<=0||count%(stride*block))
        throw std::invalid_argument("wrong matched geometry or incomplete block");
    int steps=l==3?1:4;
    slice::Box box(l,n,s,seam);smeared::SpatialAPE observer(l,n);
    Random rng(seed);auto field=box.initial(rng,seed%2);smeared::Moments sum{};double plaq=0.;
    std::cout<<std::setprecision(13)<<"# L "<<l<<" N "<<n<<" beta "<<beta<<" shift "<<s<<" class "<<seam
             <<" alpha 0.4 steps "<<steps<<" b "<<s<<" side "<<s<<" warm "<<warm<<" count "<<count<<" stride "<<stride
             <<" block "<<block<<" seed "<<seed<<" hot "<<seed%2<<"\n";
    for(int i=1;i<=warm+count;++i){
        box.sweep(field,beta,rng);
        int t=i-warm;if(t<=0||t%stride)continue;
        auto smooth=smeared::read_matched(box,observer.apply(field,steps),l);
        auto raw=smeared::read_matched(box,field,l);
        for(int k=0;k<4;++k){sum[k]+=smooth[k];sum[k+4]+=raw[k];}
        plaq+=box.action(field)/(6*l*l*l*n);
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<plaq/block;plaq=0.;
        for(double& x:sum){std::cout<<' '<<x/block;x=0.;}
        std::cout<<'\n';
    }
}
#endif
