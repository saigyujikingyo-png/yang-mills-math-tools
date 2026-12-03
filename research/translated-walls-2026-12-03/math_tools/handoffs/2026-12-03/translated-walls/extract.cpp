// Read-only replay of an established external stream. No conditional resampling.
#include "physical-transfer.hpp"
#include <fstream>
int main(int argc,char** argv) {
    if(argc!=6)throw std::invalid_argument("chain,outer,warmup,stride,output");
    constexpr int T=288;
    int i=std::stoi(argv[1]);
    Random rng(std::stoull(argv[2])+1000000007ULL*side+1000003ULL*i);
    boundary::Lattice box(side,T,true);
    auto f=box.initialize(rng,i%2);
    for(int j=0;j<std::stoi(argv[3])+std::stoi(argv[4]);j++)box.sweep(f,beta,rng);
    auto q=SlabMeasurement(T).measure(f);
    auto a=[&](int t){return std::sqrt(double(volume))*(q[t][0][1]+q[t][1][1]+q[t][2][1])/3.;};
    std::ofstream file(argv[5],std::ios::binary);
    for(int d=0;d<=4;d++){
        double s=0.;
        for(int t=0;t<T;t++)s+=a(t)*a((t+d)%T)/(4096*T);
        file.write(reinterpret_cast<const char*>(&s),sizeof(double));
    }
    for(int t=-4;t<=4;t++){
        file.write(reinterpret_cast<const char*>(f.data()+((t+T)%T)*4*volume),4*volume*sizeof(Q));
    }
    if(!file)throw std::runtime_error("short write");
}
