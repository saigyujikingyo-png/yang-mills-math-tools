// Replay the original 12^4 chains and integrate one color of temporal links.
#define YM_RADIAL_PROFILE_NO_MAIN
#include "radial_shell_wilson_profile.cpp"

using radial::Grid;
using boundary::Field;
constexpr int length=12;
constexpr double beta=2.299188;

Q conditional_mean(const Q& staple) {
    const double r2=beta*beta*dot(staple,staple);
    double denominator=64;
    for(int n=31;n>=2;--n) denominator=2*n+r2/denominator;
    Q result=staple;
    for(double& x:result) x*=beta/denominator;
    return result;
}

void measure(const Grid& grid,const boundary::Lattice& box,const Field& field) {
    Field means(field.size());
    for(size_t e=0;e<field.size();++e) means[e]=conditional_mean(box.edge_staple(field,e));
    using Slices=std::array<std::array<std::array<double,length>,6>,4>;
    std::array<Slices,3> output{}; // raw, then each of the two parity conditionings
    for(int s=0;s<grid.v;++s) {
        const auto x=grid.coords(s);
        const int parity=x[0]+x[1]+x[2]+x[3];
        int plane=0;
        for(int i=0;i<4;++i) for(int j=i+1;j<4;++j,++plane) {
            int a=4*s+i,b=4*grid.plus[s][i]+j,c=4*s+j,d=4*grid.plus[s][j]+i;
            Q left=mul(field[a],field[b]),right=mul(field[c],field[d]);
            double raw=1-dot(left,right);
            for(int time=0;time<4;++time) {
                int t=x[time];
                output[0][time][plane][t]+=raw;
                double first=raw,second=raw;
                if(time==i) {
                    first=1-dot(mul(means[a],field[b]),right);
                    second=1-dot(left,mul(field[c],means[d]));
                } else if(time==j) {
                    first=1-dot(left,mul(means[c],field[d]));
                    second=1-dot(mul(field[a],means[b]),right);
                }
                int color=(parity-t)%2;
                output[1+color][time][plane][t]+=first;
                output[2-color][time][plane][t]+=second;
            }
        }
    }
    for(auto& sample:output) for(auto& axis:sample) for(auto& plane:axis) {
        for(double& x:plane) x/=length*length*length;
        std::cout.write(reinterpret_cast<const char*>(plane.data()),sizeof(double)*plane.size());
    }
}

int main(int argc,char** argv) {
    if(argc!=4) throw std::invalid_argument("chain, frame count, archived warm log");
    const int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]);
    if(chain<0 || chain>=12 || frames<1 || frames>192) throw std::invalid_argument("archive range");
    const int warm=chain%4>=2?768:512;
    Random random(633014278880917ULL+472193843ULL*length+92011793ULL*chain);
    boundary::Lattice box(length,length,true);
    Grid grid(length);
    auto field=box.initialize(random,chain%2);
    std::ifstream log(argv[3]); std::string line;
    if(!std::getline(log,line)) throw std::runtime_error("missing warm record");
    for(int step=1;step<=warm;++step) {
        box.sweep(field,beta,random);
        if(step%128==0) {
            if(!std::getline(log,line)) throw std::runtime_error("short warm record");
            double value=0;
            for(double p:box.magnetic(field)) value+=p/length;
            if(std::stoi(line.substr(0,line.find(',')))!=step ||
               std::abs(value-std::stod(line.substr(line.find(',')+1)))>3e-11)
                throw std::runtime_error("warm trajectory mismatch");
        }
    }
    for(int frame=0;frame<frames;++frame) {
        for(int k=0;k<4;++k) box.sweep(field,beta,random);
        measure(grid,box,field);
    }
    if(!std::cout) throw std::runtime_error("incomplete output");
}
