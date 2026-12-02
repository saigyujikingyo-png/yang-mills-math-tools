// One node of a temperature ladder for the translation-projected Wilson trace.
#define YM_PROJECTED_WILSON_NO_MAIN
#include "mixed_character_overlap.cpp"

int main(int argc,char** argv) {
    using namespace chars;
    if(argc==2 && std::string(argv[1])=="--check") {
        Random rng(825518451102ULL);
        for(int n : {4,8}) {
            for(double coupling : {0.0,1.207,beta}) {
                Box circle(n,coupling);
                circle.check(rng);
                auto field=circle.initial(rng,true);
                if(coupling==0.0) for(double p : circle.chart(field,1,0).prob)
                    if(p!=0.25) throw std::logic_error("zero-coupling projected trace");
            }
        }
        return 0;
    }
    if(argc!=8) return 2;
    const int n=std::stoi(argv[1]), node=std::stoi(argv[2]), warm=std::stoi(argv[3]);
    const int count=std::stoi(argv[4]), stride=std::stoi(argv[5]), chain=std::stoi(argv[6]);
    const auto seed=std::stoull(argv[7]);
    constexpr int intervals=16;
    if(node<0 || node>intervals || warm<0 || count<=0 || stride<=0 || count%stride || chain<0) return 2;
    const double coupling=beta*node/intervals;
    Random rng(seed);
    Box circle(n,coupling);
    auto field=circle.initial(rng,chain%2);
    Labels tags(n);
    tags.back()=chain%4;
    std::cout<<std::setprecision(15)<<"# n "<<n<<" node "<<node<<" beta "<<coupling
             <<" warm "<<warm<<" count "<<count<<" stride "<<stride
             <<" chain "<<chain<<" seed "<<seed<<"\n# sweep action\n";
    for(int sweep=1;sweep<=warm+count;++sweep) {
        circle.sweep(field,tags,rng);
        circle.labels(field,tags,rng,false);
        if(sweep>warm && (sweep-warm)%stride==0)
            std::cout<<sweep-warm<<' '<<circle.action(field,tags)<<'\n';
    }
    return 0;
}
