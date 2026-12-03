// Independent follow-up to the cyclic-word counterpair. No original source coefficients change.
#include "cyclic-source.hpp"
namespace {
using Summary = std::array<double,23>;
int wrap_trial(int t,int period) {return (t+period)%period;}

Summary moments(const Series& m,int offset,int step) {
    const int period=int(m.size());
    const double unit=double(volume*step)/(period*3);
    Summary sum{};
    for(int t=offset;t<period;t+=step) for(int a=0;a<3;++a) {
        auto read=[&](int h,int word) {
            const auto& f=m[wrap_trial(t+h,period)];
            if(word==3) return (f[0][1]+f[1][1]+f[2][1])/3;
            return f[a][word];
        };
        auto pair=[&](int k,int i,int j) {
            auto cut=[&](int u,int v) {
                const double l=i==2 ? -read(-u-2,i) : read(-u,i);
                return l*read(v,j);
            };
            const int u=k/2,v=k-u;
            return (cut(u,v)+cut(v,u))*.5;
        };
        for(int k=0;k<=3;++k) {
            sum[3*k] += unit*pair(k,0,0);
            sum[3*k+1] += unit*(pair(k,0,1)+pair(k,1,0))*.5;
            sum[3*k+2] += unit*pair(k,1,1);
            sum[19+k] += unit*pair(k,3,3);
        }
        for(int k=2;k<=4;++k) for(int i=0;i<2;++i)
            sum[12+2*(k-2)+i] += unit*(pair(k,i,2)+pair(k,2,i))*.5;
        sum[18] += unit*pair(4,2,2);
    }
    return sum;
}

std::array<Summary,2> measure_trial(const boundary::Field& initial,const boundary::Lattice& box,
                 SlabMeasurement& reader,int first,int draws,uint64_t key) {
    const Series raw=reader.measure(initial);
    const int period=int(raw.size());
    std::array<Summary,2> out{moments(raw,0,1),Summary{}};
    for(int offset=first;offset<width;offset+=2) {
        auto f=initial;
        Series avg=raw;
        std::deque<Random> rng;
        for(int b=0;b<period/width;++b) rng.emplace_back(key+1000*offset+b);
        for(int k=1;k<draws;++k) {
            for(int b=0;b<period/width;++b) for(int j=0;j<width;++j) {
                int t=wrap_trial(offset+b*width+j,period);
                for(int i=0;i<volume;++i) for(int h=0;h<4;++h)
                    if(j||h==0) box.update_edge(f,4*(t*volume+i)+h,beta,rng[b]);
            }
            auto v=reader.measure(f);
            for(int t=0;t<period;++t) for(int a=0;a<3;++a) for(int i=0;i<3;++i)
                avg[t][a][i]+=v[t][a][i];
        }
        for(auto& t:avg) for(auto& a:t) for(auto& v:a) v/=draws;
        for(int t=offset;t<period;t+=width) for(int i=0;i<volume;++i) for(int h=1;h<4;++h)
            if(f[4*(t*volume+i)+h]!=initial[4*(t*volume+i)+h]) throw std::logic_error("changed cut");
        auto v=moments(avg,offset,width);
        for(int i=0;i<23;++i) out[1][i]+=v[i]/2;
    }
    return out;
}
}

int main(int argc,char** argv) {
    if(argc!=8) throw std::invalid_argument("chain frames warmup stride draws outer inner");
    int id=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),draws=std::stoi(argv[5]);
    const int period=224;
    Random rng(std::stoull(argv[6])+1000003ULL*id);
    boundary::Lattice box(side,period,true);
    auto f=box.initialize(rng,id%2!=0);
    SlabMeasurement reader(period);
    for(int j=0;j<warm;++j) box.sweep(f,beta,rng);
    std::cout<<std::setprecision(17);
    for(int j=0;j<frames;++j) {
        for(int h=0;h<stride;++h) box.sweep(f,beta,rng);
        auto data=measure_trial(f,box,reader,(id+j)%2,draws,
                                std::stoull(argv[7])+1000000000ULL*id+100000ULL*j);
        std::cout<<id<<','<<j;
        for(auto& v:data) for(double x:v) std::cout<<','<<x;
        std::cout<<'\n';
    }
}
