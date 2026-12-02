// Independent ordinary Wilson sewing experiment. All actions/links use the established sampler.
#define YM_SEWN_NO_MAIN
#include "mixed_paired_sewn.cpp"
#include <chrono>

int main(int argc,char** argv){
    using namespace sewn;
    if(argc==2 && std::string(argv[1])=="check"){
        Random rng(1419026640573ULL);Box(12,6).check(rng);return 0;
    }
    if(argc!=10)throw std::invalid_argument("K left right burn draws stride seed hot overrelax");
    int k=std::stoi(argv[1]),burn=std::stoi(argv[4]),draws=std::stoi(argv[5]);
    int stride=std::stoi(argv[6]),over=std::stoi(argv[9]);
    double left=std::stod(argv[2]),right=std::stod(argv[3]);
    if(over!=0 || k<2 || left<0 || right>1 || right<=left ||
       burn<0 || draws<1 || stride<1 || draws%stride)throw std::invalid_argument("invalid range");
    auto seed=std::stoull(argv[7]);int hot=std::stoi(argv[8]);
    constexpr double beta=2.299188;
    Box box(12,6);Random rng(seed);std::vector<Field> states;
    for(int j=0;j<k;++j)states.push_back(box.initial(rng,hot));
    std::vector<int> ids(k),accept(k-1),tries(k-1);
    std::vector<double> score(k);std::iota(ids.begin(),ids.end(),0);
    double delta=(right-left)/(k-1);
    std::cout<<std::setprecision(14)<<"# L 12 T 6 beta "<<beta<<" K "<<k<<" left "<<left<<" right "<<right
             <<" warm "<<burn<<" measured "<<draws<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<" sewn 1\n";
    std::cout<<"# sweep scores all_walker_ids\n";
    auto start=std::chrono::steady_clock::now();
    for(int i=1;i<=burn+draws;++i){
        for(int j=0;j<k;++j){
            box.sweep(states[j],rng,beta,left+j*delta);
            score[j]=box.score(states[j],beta);
        }
        for(int j=i%2;j<k-1;j+=2){
            if(i>burn)++tries[j];
            if(std::log(rng.uniform())<delta*(score[j]-score[j+1])){
                states[j].swap(states[j+1]);std::swap(score[j],score[j+1]);std::swap(ids[j],ids[j+1]);
                if(i>burn)++accept[j];
            }
        }
        if(i>burn&&(i-burn)%stride==0){
            std::cout<<i-burn;
            for(auto z:score)std::cout<<' '<<z;
            for(auto id:ids)std::cout<<' '<<id;
            std::cout<<'\n';
        }
    }
    std::cout<<"# swaps";for(int j=0;j<k-1;++j)std::cout<<' '<<accept[j]<<'/'<<tries[j];
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"\n# elapsed "<<seconds<<" sec_per_window_sweep "<<seconds/(k*(burn+draws))<<'\n';
}
