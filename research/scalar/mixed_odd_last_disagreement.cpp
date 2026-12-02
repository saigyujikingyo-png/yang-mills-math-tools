#define YM_ODD_WILSON_LIBRARY
#include "mixed_odd_wilson.cpp"

int main(int argc,char** argv) {
    if(argc!=3 && argc!=4){std::cerr<<"seam chain [replicate]\n";return 2;}
    const int seam=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    const bool repeat=argc==4;
    if(seam<0 || seam>2 || chain<0 || chain>=16 || (repeat && std::string(argv[3])!="replicate"))
        throw std::invalid_argument("design");
    constexpr int l=6,stride=8;
    const int warm=repeat?4096:1024,count=repeat?4096:1536;
    constexpr double beta=2.510363;
    const auto seed=17300473117ULL+4700000000ULL*repeat+1000076ULL*seam+104729ULL*chain;
    Random rng(seed);
    slice::Box box(l,l,2,seam);
    smeared::SpatialAPE smooth(l,l);
    odd::Reader reader(l,seam);
    auto field=box.initial(rng,seed%2);
    std::cout<<std::setprecision(14)<<"# seam "<<seam<<" chain "<<chain<<" seed "<<seed<<"\n";
    std::array<double,6> block{};
    for(int i=1;i<=warm+count;++i) {
        box.sweep(field,beta,rng);
        const int t=i-warm;
        if(t<=0 || t%stride)continue;
        std::array<double,6> frame{};
        const auto n=reader.scan(box,smooth.apply(field,4),{1,2},
            [&](int left,int right,const std::array<odd::Pair,3>& h) {
                int last=0;
                for(int b:{1,2})if(h[b][0]*h[b][1]<0)last=b;
                frame[last]+=left*right;
                frame[3+last]+=1;
            });
        for(int j=0;j<6;++j)block[j]+=frame[j]/n;
        if(t%(8*stride))continue;
        std::cout<<t;
        for(double& v:block){std::cout<<' '<<v/8;v=0.;}
        std::cout<<"\n";
    }
}
