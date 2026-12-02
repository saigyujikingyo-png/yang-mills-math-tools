// Rank correlations of time-slice scalars on three independent untwisted Wilson tori.
#define main ym_rank_original_slab_main
#include "../slabs/heatbath.cpp"
#undef main

namespace rank_measure {
using Slice=std::array<double,3>;
using Profiles=std::array<std::vector<Slice>,3>;
using Reading=std::array<double,18>;

int sign(double value) {return (value>0)-(value<0);}

Reading correlations(const Profiles& values,int jump) {
    const int n=static_cast<int>(values[0].size());
    if(n<=3*jump || jump<1 || int(values[1].size())!=n || int(values[2].size())!=n)
        throw std::invalid_argument("invalid three-circle period");
    Reading out{};
    std::vector<int> comparisons(n*n);
    std::array<std::array<std::vector<double>,3>,3> ranks;
    for(int op=0;op<3;++op){
        for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
            ranks[i][j].assign(n,0.);
            ranks[j][i].assign(n,0.);
            for(int s=0;s<n;++s)for(int u=0;u<n;++u){
                const int z=sign(values[i][s][op]-values[j][u][op]);
                comparisons[s*n+u]=z;
                ranks[i][j][s]+=z/double(n);
                ranks[j][i][u]-=z/double(n);
            }
            for(int lag=1;lag<=3;++lag){
                int shift=lag*jump;
                long long sum=0;
                for(int s=0;s<n;++s)for(int u=0;u<n;++u)
                    sum+=comparisons[s*n+u]*comparisons[((s+shift)%n)*n+(u+shift)%n];
                out[6*op+2*(lag-1)]+=double(sum)/(3*n*n);
            }
        }
        for(int lag=1;lag<=3;++lag){
            const int shift=lag*jump;
            double sum=0;
            for(int i=0;i<3;++i)for(int s=0;s<n;++s){
                int u=(s+shift)%n, j=(i+1)%3, k=(i+2)%3;
                sum+=ranks[i][j][s]*ranks[i][k][u]+ranks[i][k][s]*ranks[i][j][u];
            }
            out[6*op+2*(lag-1)+1]=sum/(6*n);
        }
    }
    return out;
}

void check() {
    Profiles x;
    for(int i=0;i<3;++i)for(int t=0;t<9;++t)
        x[i].push_back({double((7*i+3*t+t*t)%17),double((2*i+t)%3),double(i)});
    auto fast=correlations(x,2);
    for(int op=0;op<3;++op)for(int k=1;k<=3;++k){
        double a=0,b=0;
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)if(i!=j){
            const int ref=3-i-j;
            for(int t=0;t<9;++t)for(int u=0;u<9;++u){
                const int z=sign(x[i][t][op]-x[j][u][op]),v=(t+2*k)%9;
                a+=z*sign(x[i][v][op]-x[j][(u+2*k)%9][op]);
                for(int w=0;w<9;++w)b+=z*sign(x[i][v][op]-x[ref][w][op]);
            }
        }
        const int h=6*op+2*(k-1);
        if(std::abs(a/(6*81)-fast[h])>1e-12 || std::abs(b/(6*729)-fast[h+1])>1e-12)
            throw std::logic_error("three independent copy permutations or time offsets");
    }
    std::cout<<"Ordered-pair direct sums, six reference assignments, and ties agree.\n";
}
}

int main(int argc,char** argv) {
    using namespace rank_measure;
    if(argc==2 && std::string(argv[1])=="--check"){check();return 0;}
    if(argc!=10){std::cerr<<"L N beta jump warm measured stride seed hot\n";return 2;}
    const int l=std::stoi(argv[1]),n=std::stoi(argv[2]),jump=std::stoi(argv[4]),
        warm=std::stoi(argv[5]),measured=std::stoi(argv[6]),stride=std::stoi(argv[7]),hot=std::stoi(argv[9]);
    const double beta=std::stod(argv[3]);
    const auto seed=std::stoull(argv[8]);
    if(l<3 || n<=3*jump || jump<1 || l%jump || 2*jump>=l || warm<0 || stride<1 ||
       measured<1 || measured%stride || (hot!=0 && hot!=1) || !std::isfinite(beta) || beta<=0)return 2;
    std::array<Random,3> rng{Random(seed),Random(seed+974359),Random(seed+1948718)};
    std::array<Slab,3> paths{Slab(l,n,0.,rng[0],hot,true),Slab(l,n,0.,rng[1],hot,true),
                             Slab(l,n,0.,rng[2],hot,true)};
    std::cout<<std::setprecision(15)<<"# L "<<l<<" N "<<n<<" beta "<<beta<<" jump "<<jump
             <<" warm "<<warm<<" measured "<<measured<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<"\n";
    for(int step=1;step<=warm+measured;++step){
        for(int i=0;i<3;++i)paths[i].sweep(beta,rng[i]);
        if(step<=warm || (step-warm)%stride)continue;
        Profiles values;
        for(int i=0;i<3;++i)values[i]=paths[i].matched_slices(jump);
        std::cout<<step-warm;
        for(double z:correlations(values,jump))std::cout<<' '<<z;
        std::cout<<'\n';
    }
}
