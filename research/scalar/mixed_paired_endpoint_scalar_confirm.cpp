// All time origins on a single ordinary matched fine thermal circle.
#define ENDPOINT_MEASURE_NO_MAIN
#include "mixed_paired_endpoint_measure.cpp"

int main(int argc,char** argv) {
    if(argc!=5 && argc!=6) return 2;
    int i=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    constexpr int m=12, H=m/2;
    constexpr double beta=2.510363;
    const int copies=argc==6?std::stoi(argv[5]):1;
    if(copies!=1 && copies!=2) return 2;
    const int period=copies*m;
    Random outer(90322577011851ULL+715171ULL*i+59184120959ULL*(copies-1));
    Slab box(2*m,period,0,outer,i%2,true);
    endpoint_measure::Geometry geometry(m,period);
    for(int j=0;j<warm;++j) box.sweep(beta,outer);
    std::cout<<std::setprecision(16)<<"# draw F X FX XX rawX rawFX rawXX\n";
    for(int n=0;n<count;++n) {
        for(int k=0;k<stride;++k) box.sweep(beta,outer);
        auto u=box.snapshot();
        std::vector<double> f(period),x(period),raw(period);
        for(int t=0;t<period;++t) {
            f[t]=geometry.middle(u,t);
            auto q=geometry.endpoint(u,t);
            x[t]=q.smooth;
            raw[t]=q.raw;
        }
        std::array<double,7> sums{};
        for(int t=0;t<period;++t) {
            int far=(t+H)%period;
            double flux=(copies==1?(f[t]+f[far])/2:f[t])-.62;
            double p=(x[t]+x[far])/2-.99;
            double r=(raw[t]+raw[far])/2-.65;
            std::array<double,7> row{flux,p,flux*p,p*p,r,flux*r,r*r};
            for(size_t k=0;k<row.size();++k) sums[k]+=row[k]/period;
        }
        std::cout<<n;
        for(double z:sums) std::cout<<" "<<z;
        std::cout<<"\n";
    }
}
