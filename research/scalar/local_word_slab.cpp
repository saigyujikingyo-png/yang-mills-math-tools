// Conditional Wilson slab sweeps and the conditional mean of one central face.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace frozen {
#include "paired_survival_orbit.cpp"
}

namespace slab_word {
using namespace frozen;
using orbit::Arm;
using slice::Fields;
constexpr int side=12, period=6, volume=side*side*side, copies=8, degree=24;
constexpr double beta=2.299188;
using Coefficients = std::array<double,degree+2>;

Coefficients times_trace(const Coefficients& input) {
    Coefficients out{};
    for (int n=0;n<=degree+1;++n) {
        if(n>0) out[n-1]+=.5*input[n];
        if(n<=degree) out[n+1]+=.5*input[n];
    }
    return out;
}
Coefficients face_weights() {
    Coefficients sum{},power{};
    power[0]=1;
    for(int k=0;k<=degree;++k) {
        for(size_t n=0;n<sum.size();++n) sum[n]+=power[n];
        power=times_trace(power);
        for(double& v:power) v*=beta/(k+1);
    }
    return sum;
}

double conditional_face(const Arm& arm,const Fields& f,int offset,int y,int z) {
    auto index=[&](int x,int j,int mu){return 4*(volume*offset+x+side*(j+side*z))+mu;};
    std::array<int,4> edges{index(0,y,1),index(1,y,2),index(0,y+1,1),index(0,y,2)};
    Q a=f[2*edges[0]], b=f[2*edges[1]], c=f[2*edges[2]], d=f[2*edges[3]];
    Q ab=mul(a,b), dc=mul(d,c);
    std::array<Q,4> central{mul(dc,inverse(b)),mul(inverse(a),dc),
                            mul(inverse(d),ab),mul(ab,inverse(c))};
    std::array<Q,4> axes;
    Coefficients attenuation;
    attenuation.fill(1.);
    for(size_t j=0;j<4;++j) {
        Q h=arm.staple(f,edges[j]);
        for(size_t k=0;k<h.size();++k) h[k]-=central[j][k];
        const double length=std::sqrt(dot(h,h)), field=length*beta;
        if(length>0) for(double& v:h) v/=length;
        axes[j]=length>0?h:identity;
        // Downward recurrence for I_(n+1)(field)/I_n(field).
        std::array<double,degree+2> ratios{};
        double ratio=0;
        for(int n=64;n>0;--n) {
            ratio=field/(2.*(n+1)+field*ratio);
            if(n<=degree+1) ratios[n]=ratio;
        }
        double cumulative=1;
        for(int n=1;n<=degree+1;++n) {
            cumulative*=ratios[n];
            attenuation[n]*=cumulative;
        }
    }
    double alignment=dot(mul(axes[0],axes[1]),mul(axes[3],axes[2]));
    static const auto weight=face_weights(), numerator=times_trace(weight);
    double prev=0, character=1, num=0, denom=0;
    for(size_t n=0;n<weight.size();++n) {
        denom+=weight[n]*attenuation[n]*character;
        num+=numerator[n]*attenuation[n]*character;
        const double next=2*alignment*character-prev;
        prev=character;
        character=next;
    }
    if(!(denom>.099 && std::abs(num)<=denom+1e-12)) throw std::runtime_error("bad face integral");
    return num/denom;
}

Fields read_field(const std::string& path) {
    std::ifstream source(path,std::ios::binary);
    if(!source) throw std::runtime_error("missing Wilson field");
    Fields field(8*period*volume);
    for(size_t i=0;i<field.size();i+=2) {
        std::array<float,4> row;
        if(!source.read(reinterpret_cast<char*>(row.data()),sizeof(row))) throw std::runtime_error("short field");
        Q u{row[0],row[1],row[2],row[3]};
        if(std::abs(dot(u,u)-1)>2e-6) throw std::runtime_error("nonunit input");
        slice::put(field,i,normalized(u));
    }
    if(source.peek()!=std::ifstream::traits_type::eof()) throw std::runtime_error("long field");
    return field;
}
void run(const std::string& path,int chain,int draw,bool reflected) {
    const auto field=read_field(path);
    for(int width:{2,3}) {
        if(reflected && width!=3) continue;
        Arm arm(side,width,beta);
        for(int t=0;t<period;++t) {
            const auto initial=arm.extract(field,period,t-1,1);
            for(int replica=0;replica<copies;++replica) {
                const uint64_t id=((((chain*64+draw)*4+width)*period+t)*copies+replica);
                Random rng(72941238713ULL+1000003ULL*id);
                Fields state=initial;
                for(int n=0;n<=12;++n) {
                    if(n) arm.sweep(state,rng.uniform()<.5,rng);
                    if(n!=0 && n!=1 && n!=4 && n!=12) continue;
                    for(int z=0;z<side;++z) for(int y=0;y<side-1;++y) {
                        const double mean=conditional_face(arm,state,reflected?width-1:1,y,z);
                        std::cout.write(reinterpret_cast<const char*>(&mean),sizeof(mean));
                    }
                }
                for(int at:{0,width}) for(int v=0;v<volume;++v) for(int mu=1;mu<4;++mu) {
                    const int k=2*(4*(at*volume+v)+mu);
                    if(state[k]!=initial[k]) throw std::runtime_error("moved slab boundary");
                }
            }
        }
    }
}
}

int main(int argc,char** argv) {
    if(argc<4 || argc>5 || (argc==5 && std::string(argv[4])!="reflected"))
        throw std::invalid_argument("field chain draw [reflected]");
    slab_word::run(argv[1],std::stoi(argv[2]),std::stoi(argv[3]),argc==5);
}
