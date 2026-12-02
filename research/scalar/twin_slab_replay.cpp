// Two conditionally independent half circles, with original spatial boundary links frozen.
#define YM_RADIAL_PROFILE_NO_MAIN
#include "radial_shell_wilson_profile.cpp"

using boundary::Field;
using radial::Grid;
constexpr int side=12;
constexpr double beta=2.299188;
using Signal=std::array<std::array<double,side>,3>;

Signal shear(const Grid& grid,const Field& f,int axis) {
    std::array<std::array<std::array<double,side>,4>,4> faces{};
    for(int x=0;x<grid.v;++x) {
        int t=grid.coords(x)[axis];
        for(int i=0;i<4;++i) for(int j=i+1;j<4;++j)
            faces[i][j][t]+=1-dot(mul(f[4*x+i],f[4*grid.plus[x][i]+j]),
                                   mul(f[4*x+j],f[4*grid.plus[x][j]+i]));
    }
    auto value=[&](int i,int j,int t){return faces[std::min(i,j)][std::max(i,j)][t]/(side*side*side);};
    Signal signal{};
    for(int t=0;t<side;++t) {
        int n=0;
        for(int i=0;i<4;++i) if(i!=axis) {
            for(int j=0;j<4;++j) if(j!=i && j!=axis)
                signal[n][t]+=value(axis,j,t)-(value(i,j,t)+value(i,j,(t+1)%side))/2;
            ++n;
        }
        double mean=(signal[0][t]+signal[1][t]+signal[2][t])/3;
        for(auto& s:signal) s[t]-=mean;
    }
    return signal;
}

void write_signal(const Signal& signal,double scale=1) {
    for(auto component:signal) {
        for(double& x:component) x*=scale;
        std::cout.write(reinterpret_cast<const char*>(component.data()),sizeof(double)*side);
    }
}

void conditional_sample(const Grid& grid,const boundary::Lattice& box,const Field& f,
                        int chain,int frame,int axis) {
    int offset=(frame/8+axis)%6;
    unsigned long long seed=1469598103934665603ULL+
        1000003ULL*chain+1009ULL*frame+37ULL*axis;
    Random left(seed),right(seed+9223372036854775808ULL);
    std::array<std::vector<int>,2> edges;
    for(int x=0;x<grid.v;++x) {
        int local=(grid.coords(x)[axis]+side-offset)%side;
        for(int d=0;d<4;++d)
            if(d==axis || local%6!=0) edges[local/6].push_back(4*x+d);
    }
    Field field=f;
    write_signal(shear(grid,f,axis));
    Signal sum{};
    for(int step=1;step<=16;++step) {
        for(int edge:edges[0]) box.update_edge(field,edge,beta,left);
        for(int edge:edges[1]) box.update_edge(field,edge,beta,right);
        auto sample=shear(grid,field,axis);
        for(int i=0;i<3;++i) for(int t=0;t<side;++t) sum[i][t]+=sample[i][t];
        if(step==4 || step==16) write_signal(sum,1./step);
    }
}

int main(int argc,char** argv) {
    if(argc!=2) throw std::invalid_argument("original chain number");
    int chain=std::stoi(argv[1]);
    if(chain<0 || chain>=12) throw std::invalid_argument("chain range");
    boundary::Lattice box(side,side,true);
    Grid grid(side);
    Field field(4*grid.v);
    bool holdout=std::getenv("YM_TWIN_SLAB_CONFIRM")!=nullptr;
    for(int frame=0;frame<192;++frame) {
        if(bool(frame%8)!=holdout) continue;
        if(!std::cin.read(reinterpret_cast<char*>(field.data()),sizeof(field[0])*field.size()))
            throw std::runtime_error("incomplete input field");
        for(int axis=0;axis<4;++axis) conditional_sample(grid,box,field,chain,frame,axis);
    }
    if(!std::cout) throw std::runtime_error("incomplete conditional output");
}
