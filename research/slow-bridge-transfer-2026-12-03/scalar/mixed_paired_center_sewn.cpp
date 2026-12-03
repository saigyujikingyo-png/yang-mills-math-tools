// Two ordinary time circles projected onto zero spatial electric flux, sewn into one.
#define YM_SEWN_NO_MAIN
#include "mixed_paired_sewn.cpp"

namespace center_sewn {
using namespace sewn;
using Signs=std::array<int,12>;
using Sums=std::array<double,12>;

struct Configuration {
    Field field;
    Signs signs;
};

double correction(const Sums& sums,const Signs& signs,int start) {
    double result=0.;
    for(int p=start;p<start+6;++p)result+=(signs[p]-1)*sums[p];
    return result;
}

void draw_signs(const Sums& sums,Signs& signs,double beta,double lambda,Random& rng) {
    for(int p=0;p<12;++p) {
        const double source=beta*(p<6?1-lambda:lambda)*sums[p];
        signs[p]=rng.uniform()<.5*(1+std::tanh(source))?1:-1;
    }
}

int code(const Signs& signs,int start,bool net=false) {
    int result=0;
    for(int i=0;i<3;++i) {
        const int sign=signs[start+i]*(net?signs[start+3+i]:1);
        if(sign<0)result|=1<<i;
    }
    return result;
}

double sweep(const Box& box,Configuration& state,double beta,double lambda,Random& rng) {
    const std::array<double,3> weights{1.,1-lambda,lambda};
    auto weight=[&](const Staple& p) {
        return weights[p.group]*(p.center_plane<0?1:state.signs[p.center_plane]);
    };
    for(size_t e=0;e<box.degrees();++e) {
        Q h=box.weighted_local(state.field,int(e),weight);
        const double length=std::sqrt(dot(h,h));
        if(length>0.) {
            for(auto& q:h)q/=length;
            install(state.field,2*int(e),mul(h,rng.central(beta*length)));
        } else install(state.field,2*int(e),rng.haar());
    }
    const auto sums=box.center_sums(state.field);
    draw_signs(sums,state.signs,beta,lambda,rng);
    return box.score(state.field,beta)+beta*(correction(sums,state.signs,6)-correction(sums,state.signs,0));
}

double endpoint(const Box& box,const Configuration& state,bool cross) {
    return box.action(state.field,double(cross))+correction(box.center_sums(state.field),state.signs,cross?6:0);
}

void self_test(int l,int n) {
    Box box(l,n);
    Random rng(811352723);
    box.check(rng);
    Configuration state{box.initial(rng,true),{}};
    auto fresh=box.initial(rng,true);
    for(auto& z:state.signs)z=rng.uniform()<.5?1:-1;
    auto independent=[&](bool cross,const Plaquette&,int t,int x,int i,int j) {
        const int span=j==1?1:(j==2?l:l*l);
        if(i!=0||t%n!=n-1||(x/span)%l!=l-1)return 1;
        return state.signs[(cross?6:0)+3*(t/n)+j-1];
    };
    const double lambda=.371;
    std::vector<double> deltas(box.degrees());
    double error=0.;
    for(bool cross:{false,true}) {
        double total=0.;
        box.ordinary_faces(cross,[&](const Plaquette& p,int t,int x,int i,int j) {
            const int z=independent(cross,p,t,x,i,j);
            const double old=value(state.field,p);
            total+=z*old;
            for(int edge:p) {
                const int e=edge&~1;
                const Q saved=state.field[e];
                install(state.field,e,fresh[e]);
                deltas[e/2]+=(cross?lambda:1-lambda)*z*(value(state.field,p)-old);
                install(state.field,e,saved);
            }
        });
        error=std::max(error,std::abs(total-endpoint(box,state,cross)));
    }
    std::array<double,3> weights={1,1-lambda,lambda};
    for(size_t e=0;e<box.degrees();++e) {
        const auto h=box.weighted_local(state.field,int(e),[&](const Staple& p) {
            return weights[p.group]*(p.center_plane<0?1:state.signs[p.center_plane]);
        });
        error=std::max(error,std::abs(deltas[e]-dot(h,fresh[2*e])+dot(h,state.field[2*e])));
    }
    // Changing the whole first copy by its spatial center moves a twist from
    // one joining seam to the other and leaves their net twist unchanged.
    for(int dir=1;dir<=3;++dir) {
        const double direct=endpoint(box,state,false),cross=endpoint(box,state,true);
        const int volume=l*l*l, span=dir==1?1:(dir==2?l:l*l);
        for(int t=0;t<n;++t)for(int x=0;x<volume;++x)if((x/span)%l==l-1) {
            int e=2*(4*(t*volume+x)+dir);
            Q q=state.field[e];for(auto& h:q)h=-h;
            install(state.field,e,q);
        }
        state.signs[6+dir-1]*=-1;
        state.signs[9+dir-1]*=-1;
        error=std::max({error,std::abs(direct-endpoint(box,state,false)),std::abs(cross-endpoint(box,state,true))});
    }
    if(error>3e-9)throw std::logic_error("center-sector geometry or seam comparison failed");
    std::cout<<"center signs, all local staples and twist relocation "<<error<<"\n";
}
}

int main(int argc,char** argv) {
    using namespace center_sewn;
    if(argc==4&&std::string(argv[1])=="--check") {
        self_test(std::stoi(argv[2]),std::stoi(argv[3]));
        return 0;
    }
    if(argc!=10)return 2;
    int windows=std::stoi(argv[1]),warm=std::stoi(argv[2]),count=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    auto seed=std::stoull(argv[5]);bool hot=std::stoi(argv[6]);
    int l=std::stoi(argv[7]),n=std::stoi(argv[8]);double beta=std::stod(argv[9]);
    if(windows<3||warm<0||count<=0||stride<=0||count%stride||beta<0)return 2;
    Box box(l,n);Random rng(seed);
    std::vector<Configuration> states;
    std::vector<int> labels(windows),accepted(windows-1),attempted(windows-1);
    std::vector<double> scores(windows);
    for(int i=0;i<windows;++i) {
        Configuration state{box.initial(rng,hot),{}};
        for(auto& z:state.signs)z=hot&&rng.uniform()<.5?-1:1;
        states.push_back(std::move(state));
    }
    std::iota(labels.begin(),labels.end(),0);
    std::cout<<std::setprecision(12)<<"# L "<<l<<" T "<<n<<" beta "<<beta<<" K "<<windows<<" warm "<<warm
             <<" measured "<<count<<" stride "<<stride<<" seed "<<seed<<" hot "<<hot<<" center_sewn 1\n"
             <<"# sweep scores endpoint_plaquettes endpoint_walkers direct_center_1 direct_center_2 crossed_net_center\n";
    for(int sw=1;sw<=warm+count;++sw) {
        for(int j=0;j<windows;++j)scores[j]=sweep(box,states[j],beta,double(j)/(windows-1),rng);
        for(int j=sw%2;j<windows-1;j+=2) {
            if(sw>warm)++attempted[j];
            if(std::log(rng.uniform())<(scores[j]-scores[j+1])/(windows-1)) {
                std::swap(states[j],states[j+1]);std::swap(scores[j],scores[j+1]);std::swap(labels[j],labels[j+1]);
                if(sw>warm)++accepted[j];
            }
        }
        if(sw>warm&&(sw-warm)%stride==0) {
            std::cout<<sw-warm;for(auto x:scores)std::cout<<" "<<x;
            std::cout<<" "<<endpoint(box,states.front(),false)/box.nfaces()<<" "<<endpoint(box,states.back(),true)/box.nfaces()
                     <<" "<<labels.front()<<" "<<labels.back()<<" "<<code(states.front().signs,0)
                     <<" "<<code(states.front().signs,3)<<" "<<code(states.back().signs,6,true)<<"\n";
        }
    }
    std::cout<<"# swaps";for(int j=0;j<windows-1;++j)std::cout<<" "<<accepted[j]<<"/"<<attempted[j];std::cout<<"\n";
}
