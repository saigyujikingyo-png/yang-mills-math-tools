// Two independent spatial interiors for shear pairs separated by (2,2,2).
#define YM_SHEAR_CANCEL_OBSERVER_NO_MAIN
#include "shear_cancel_observer.cpp"

namespace {
constexpr int lags[] = {0,1,4,5,6};
constexpr int spatial_sites = fifth::volume;

int opposite(int x) {
    return ((x+2)%4) + 4*((x/4+2)%4) + 16*((x/16+2)%4);
}

void correlations(const SheetSignal& field, int stride, int cut, bool centers_only) {
    for (int lag: lags) {
        double sum=0;
        int count=0;
        for (int t=0;t<12;++t) for (int x=0;x<spatial_sites;++x) {
            if (centers_only && (x/stride+4-cut)%2==0) continue;
            const Triple& left=field[spatial_sites*t+x];
            const Triple& right=field[spatial_sites*((t+lag)%12)+opposite(x)];
            for (int i=0;i<3;++i) sum+=left[i]*right[i];
            ++count;
        }
        double mean=sum/(3*count);
        std::cout.write(reinterpret_cast<const char*>(&mean),sizeof(mean));
    }
}

void calibration(const SheetSignal& field) {
    std::array<Triple,12> totals{};
    for (int t=0;t<12;++t) for (int x=0;x<spatial_sites;++x)
        for (int i=0;i<3;++i) totals[t][i]+=field[spatial_sites*t+x][i];
    for (int lag=1;lag<=6;++lag) {
        double sum=0;
        for (int t=0;t<12;++t) for (int i=0;i<3;++i)
            sum+=totals[t][i]*totals[(t+lag)%12][i];
        double mean=sum/(3*12*spatial_sites);
        std::cout.write(reinterpret_cast<const char*>(&mean),sizeof(mean));
    }
}

void time_correlations(const SheetSignal& field,int offset, bool raw) {
    for (int lag : {0,1,2,5,6}) {
        if ((lag==0)!=raw) continue;
        int depth=-1;
        if (!raw) for (int t=0;t<12;++t) {
            int u=(t+lag)%12;
            if (u/6!=t/6)
                depth=std::max(depth,std::min({t%6,5-t%6,u%6,5-u%6}));
        }
        double sum=0;
        int count=0;
        for (int p=0;p<12;++p) {
            int q=(p+lag)%12;
            if (!raw && (p/6==q/6 || std::min({p%6,5-p%6,q%6,5-q%6})!=depth)) continue;
            for (int x=0;x<spatial_sites;++x) {
                const auto& a=field[spatial_sites*((p+offset)%12)+x];
                const auto& b=field[spatial_sites*((q+offset)%12)+x];
                for(int i=0;i<3;++i) sum+=a[i]*b[i];
                ++count;
            }
        }
        double mean=sum/(3*count);
        std::cout.write(reinterpret_cast<const char*>(&mean),sizeof(mean));
    }
}

void time_slab(const boundary::Lattice& lattice, const boundary::Field& initial,
               int offset,int sweeps,Random& first,Random& second) {
    auto field=initial;
    SheetSignal means{};
    for(int k=0;k<sweeps;++k) {
        for(int s=0;s<12*spatial_sites;++s) {
            int position=(s/spatial_sites+12-offset)%12;
            Random& stream=position<6 ? first : second;
            for(int d=0;d<4;++d)
                if(d==0 || position%6!=0) lattice.update_edge(field,4*s+d,fifth::beta,stream);
        }
        auto shear=local_shear(field);
        for(size_t s=0;s<means.size();++s)
            for(int i=0;i<3;++i) means[s][i]+=shear[s][i]/sweeps;
    }
    time_correlations(means,offset,false);
}
}

int main(int argc,char** argv) {
    if (argc!=7 && argc!=8) throw std::invalid_argument("chain frames warmup stride seed spatial_inner [time_inner]");
    const int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    const int outer_stride=std::stoi(argv[4]),inner=std::stoi(argv[6]);
    if (chain<0 || frames<=0 || warm<0 || outer_stride<1 || inner<=0)
        throw std::invalid_argument("invalid replay design");
    const auto seed=std::stoull(argv[5]);
    boundary::Lattice lattice(4,12,true);
    Random outer(seed+1000003ULL*chain);
    Random left(seed+4253947ULL+1193407ULL*chain),right(seed+238594037ULL+2480639ULL*chain);
    Random first(seed+97837ULL+1900283ULL*chain),second(seed+91827364573ULL+2129929ULL*chain);
    const int temporal=argc==8 ? std::stoi(argv[7]) : 0;
    if(argc==8 && temporal<1) throw std::invalid_argument("time sweep count must be positive");
    auto field=lattice.initialize(outer,chain%2!=0);
    for (int k=0;k<warm;++k) lattice.sweep(field,fifth::beta,outer);
    for (int f=0;f<frames;++f) {
        for (int k=0;k<outer_stride;++k) lattice.sweep(field,fifth::beta,outer);
        const int axis=1+(f+chain)%3, cut=((f+chain)/3)%2;
        const int stride=1<<(2*(axis-1));
        auto raw=local_shear(field);
        calibration(raw);
        correlations(raw,stride,cut,false);
        auto sample=field;
        SheetSignal average{};
        for (int k=0;k<inner;++k) {
            for (int s=0;s<spatial_sites*12;++s) {
                const int position=(s/stride+4-cut)%4;
                Random& stream=position<2 ? left : right;
                for (int d=0;d<4;++d)
                    if (d==axis || position%2!=0)
                        lattice.update_edge(sample,4*s+d,fifth::beta,stream);
            }
            auto shear=local_shear(sample);
            for (size_t s=0;s<average.size();++s)
                for (int i=0;i<3;++i) average[s][i]+=shear[s][i]/inner;
        }
        correlations(average,stride,cut,true);
        if (temporal) {
            time_correlations(raw,0,true);
            time_slab(lattice,field,(f+chain)%6,temporal,first,second);
        }
    }
}
