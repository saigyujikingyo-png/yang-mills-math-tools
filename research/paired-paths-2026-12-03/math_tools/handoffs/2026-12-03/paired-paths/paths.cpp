// Included after a temporary copy of the public Slab, exposing only that copy's internals.
#include <iomanip>
#include <stdexcept>
#include <iostream>
#include <cstdlib>
#include <algorithm>
namespace paired {
constexpr int V=216;
constexpr double beta=2.510363;

double logz(double norm2){
    // Z(t) = sum (t^2/4)^k / (k!(k+1)!), for the Haar probability measure on SU(2).
    const double v=.25*beta*beta*norm2;
    if(v>58.)throw std::runtime_error("invalid staple");
    static const auto coefficients=[](){
        std::array<double,41> c{}; c[0]=1.;
        for(int j=1;j<=40;j++)c[j]=c[j-1]/(j*(j+1.));
        return c;
    }();
    double y=coefficients[40];
    for(int j=39;j>=0;j--)y=y*v+coefficients[j];
    return std::log(y);
}
void read_block(std::vector<Q>& v) {
    std::cin.read(reinterpret_cast<char*>(v.data()),v.size()*sizeof(Q));
    if(!std::cin)throw std::runtime_error("missing data");
    for(auto& a:v)if(std::abs(dot(a,a)-1)>2.e-8)throw std::runtime_error("nonunit");
}

struct Arm{
    Slab lat;
    std::vector<Q> start,finish,state;
    std::vector<int> fixed,even,other;
    int n;
    Arm(int n_,Random& random):lat(6,n_,0.,random,false,true),n(n_){
        start.resize(6*V);finish.resize(6*V);state.resize(4*n*V);
        read_block(state);read_block(finish);
        for(int i:lat.dynamic){
            int t=i/(4*V), x=(i/4)%V;
            bool anchor=t==0||t==n/2;
            if(anchor && i%4){
                start[fixed.size()]=state[i];fixed.push_back(i);
            }else if(i%4==0 && (anchor||t==n-1||t==n/2-1) && ((x+x/6+x/36)&1)==0){
                even.push_back(i);
            }else other.push_back(i);
        }
        if(fixed.size()!=6*V||even.size()!=2*V||fixed.size()+even.size()+other.size()!=state.size())
            throw std::runtime_error("wrong cut");
    }
    void reset(){
        for(int i:lat.dynamic)lat.links[i].value=state[i];
    }
    void set(double s){
        for(unsigned j=0;j<fixed.size();j++)
            for(int k=0;k<4;k++)lat.links[fixed[j]].value[k]=(1-s)*start[j][k]+s*finish[j][k];
    }
    double marginal(double s){
        set(s);
        double c=0;
        for(int i:even){
            const Q a=lat.staple(i); c+=logz(dot(a,a));
        }
        return c;
    }
    void update(int i,Random& random,bool reflect){
        Q a=lat.staple(i);
        double norm=std::sqrt(dot(a,a));
        if(norm==0.){if(!reflect)lat.links[i].value=random.haar();return;}
        for(double& x:a)x/=norm;
        if(reflect){
            auto& q=lat.links[i].value;
            double k=2*dot(a,q);
            for(int j=0;j<4;j++)q[j]=k*a[j]-q[j];
        }else lat.links[i].value=mul(a,random.central(beta*norm));
    }
    void sweep(Random& random,bool backward,bool reflect){
        // Conditional lift, one ordered scan on the retained coordinates, then drop the lift.
        for(auto i:even) update(i,random,false);
        if(backward){
            if(reflect)for(auto i:other) update(i,random,true);
            for(auto i=other.rbegin();i!=other.rend();++i)update(*i,random,false);
        }else{
            for(auto i:other)update(i,random,false);
            if(reflect)for(auto i=other.rbegin();i!=other.rend();++i)update(*i,random,true);
        }
    }
};
int run(int seed,int maxlevel,int mode){
    Random init(929);
    Arm a(4,init),b(8,init);
    std::cout<<std::setprecision(17);
    auto sum=[&](double s){return a.marginal(s)+b.marginal(s);};
    for(int steps=1;steps<=maxlevel;steps*=4){
        Random random(43897179ULL+183141ULL*seed+601ULL*steps+71ULL*mode);
        a.reset();b.reset();
        double work=0,sum2=0,maxterm=0,rev=0;
        for(int j=0;j<steps;j++){
            auto param=[=](int k){
                double t=k/double(steps);
                return mode==2 ? .5*(1-std::cos(3.14159265358979323846*t)):t;
            };
            double x=param(j),y=param(j+1);
            const double old=sum(x),now=sum(y);
            double dw=old-now;
            work+=dw;
            rev+=now-old;
            sum2+=dw*dw;maxterm=std::max(maxterm,std::abs(dw));
            if(j+1<steps){
                // A fair choice makes the conditional transition self-adjoint.
                a.sweep(random,random.uniform()<.5,mode!=0);
                b.sweep(random,random.uniform()<.5,mode!=0);
            }
        }
        if(std::abs(work+rev)>1e-9)throw std::runtime_error("work");
        std::cout<<seed<<","<<mode<<","<<steps<<","<<work<<","<<sum2<<","<<maxterm<<"\n";
    }
    return 0;
}
}
int main(int argc,char** argv){
    if(argc!=4)return 3;
    return paired::run(std::atoi(argv[1]),std::atoi(argv[2]),std::atoi(argv[3]));
}
