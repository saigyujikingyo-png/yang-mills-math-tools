// Finite beta ratios on ordinary, fully dynamical SU(2) periodic Wilson lattices.
#define YM_CENTER_TEMPER_NO_MAIN
#include "mixed_paired_center_temper.cpp"

namespace pressure_ladder {
using center_temper::Box;
using center_temper::Field;
struct State { Field field; double action; int walker; };
int sample(int argc,char** argv) {
    if(argc==4&&std::string(argv[1])=="--check") {
        Box box(std::stoi(argv[2]),std::stoi(argv[3]));box.check();
        Random random(63281317);auto f=box.initial(random,true);
        double action=box.ordinary_action(f),error=0;
        for(double beta:{0.,0.4,2.2,2.5}){
            action+=box.ordinary_sweep(f,beta,random);
            error=std::max(error,std::abs(action-box.ordinary_action(f)));
        }
        if(error>1e-7)throw std::logic_error("full-action update");
        std::cout<<"ordinary_action_check "<<error<<"\n";return 0;
    }
    if(argc!=11){std::cerr<<"L T beta0 beta1 K warm production stride seed hot\n";return 2;}
    int l=std::stoi(argv[1]),t=std::stoi(argv[2]),k=std::stoi(argv[5]),warm=std::stoi(argv[6]);
    int count=std::stoi(argv[7]),stride=std::stoi(argv[8]),hot=std::stoi(argv[10]);
    double low=std::stod(argv[3]),high=std::stod(argv[4]);auto seed=std::stoull(argv[9]);
    if(!(high>low&&low>=0)||k<2||warm<0||count<1||stride<1||count%stride||hot<0||hot>1)return 2;
    Box box(l,t);Random random(seed);std::vector<State> state;
    std::vector<double> beta(k);std::vector<int> attempts(k-1),accepts(k-1),phase(k),trips(k);
    for(int j=0;j<k;++j){
        auto f=box.initial(random,hot==1);
        double action=box.ordinary_action(f);state.push_back({std::move(f),action,j});
        beta[j]=low+(high-low)*j/(k-1);
    }
    std::cout<<std::setprecision(14)<<"# L "<<l<<" T "<<t<<" beta "<<low<<" "<<high
             <<" K "<<k<<" burn "<<warm<<" production "<<count<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<"\n";
    std::cout<<"# rows sweep, S_j (sum of normalized plaquette traces), low/high walker\n";
    double drift=0;
    for(int step=1;step<=warm+count;++step){
        for(int j=0;j<k;++j){
            auto& s=state[j];s.action+=box.ordinary_sweep(s.field,beta[j],random);
            if(step%128==0||step==warm+count){
                double direct=box.ordinary_action(s.field);
                drift=std::max(drift,std::abs(direct-s.action));s.action=direct;
            }
        }
        for(int j=step%2;j+1<k;j+=2){
            if(step>warm)++attempts[j];
            double lr=(beta[j+1]-beta[j])*(state[j].action-state[j+1].action);
            if(std::log(random.uniform())<lr){
                std::swap(state[j],state[j+1]);if(step>warm)++accepts[j];
            }
        }
        if(step<=warm)continue;
        int left=state.front().walker,right=state.back().walker;
        if(phase[left]==2)++trips[left];
        phase[left]=1;if(phase[right]==1)phase[right]=2;
        if((step-warm)%stride)continue;
        std::cout<<step-warm;for(const auto& s:state)std::cout<<" "<<s.action;
        std::cout<<" "<<left<<" "<<right<<"\n";
        if((step-warm)%(4*stride)==0){
            std::cout<<"# ward "<<step-warm;
            for(int j=0;j<k;++j)for(double val:box.ordinary_ward(state[j].field,beta[j]))std::cout<<" "<<val;
            std::cout<<"\n";
        }
    }
    std::cout<<"# swaps";for(int j=0;j<k-1;++j)std::cout<<" "<<accepts[j]<<"/"<<attempts[j];
    std::cout<<"\n# trips";for(int v:trips)std::cout<<" "<<v;
    std::cout<<"\n# action_drift "<<drift<<"\n";
    return drift>1e-5?3:0;
}
}
int main(int argc,char** argv){return pressure_ladder::sample(argc,argv);}
