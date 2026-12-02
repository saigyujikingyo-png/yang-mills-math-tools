// Three wall-averaged reflected pairs, replaying the existing ordinary Wilson chain.
#define main slab_original_time_filter_main
#include "../slabs/heatbath.cpp"
#undef main

class TimePairs {
    int m, l, v;
    std::vector<std::array<int,4>> plus;
public:
    explicit TimePairs(int time):m(time),l(2*time),v(l*l*l),plus(m*v) {
        if (m!=12) throw std::invalid_argument("six-cell half circle required");
        for (int s=0; s<m*v; ++s) for (int mu=0; mu<4; ++mu) {
            int step=mu==0?v:mu==1?1:mu==2?l:l*l;
            int period=mu==0?m:l;
            plus[s][mu]=s+step*((s/step)%period==period-1?1-period:1);
        }
    }
    std::array<double,6> measure(const std::vector<Q>& u,int offset) const {
        std::array<double,12> electric{}, magnetic{}, cell{};
        for (int t=0;t<m;++t) for (int s=t*v;s<(t+1)*v;++s) {
            for (int mu=0;mu<4;++mu) for (int nu=mu+1;nu<4;++nu) {
                auto first=mul(u[4*s+mu],u[4*plus[s][mu]+nu]);
                auto second=mul(u[4*s+nu],u[4*plus[s][nu]+mu]);
                (mu==0?electric[t]:magnetic[t])+=dot(first,second);
            }
        }
        for (int t=0;t<m;++t)
            cell[t]=(electric[t]+(magnetic[t]+magnetic[(t+1)%m])/2)/(6*v)-.60;
        std::array<double,6> answer{};
        for (int side=0;side<2;++side) for (int d=0;d<3;++d) {
            const int base=offset+6*side;
            answer[3*side+d]=(cell[(base+2-d)%m]+cell[(base+3+d)%m])/2;
        }
        return answer;
    }
    void run(int chain,int warm,int count,int depth,double beta) const {
        Random outer(7825119840791ULL+313633*chain),inner(3009875320709ULL+245963*chain);
        Slab box(l,m,0,outer,chain%2,true);
        for (int k=0;k<warm;++k) box.sweep(beta,outer);
        std::cout<<std::setprecision(16)<<"# chain draw depth offset central0 middle0 edge0 central1 middle1 edge1\n";
        for (int d=0;d<count;++d) {
            for (int k=0;k<4;++k) box.sweep(beta,outer);
            const int offset=(chain+d)%6;
            std::array<double,6> sums{};
            for (int k=1;k<=depth;++k) {
                if (k>1) box.sweep(beta,inner,offset,6);
                auto current=measure(box.snapshot(),offset);
                for (int j=0;j<6;++j) sums[j]+=current[j];
                if ((k&(k-1)) && k!=depth) continue;
                std::cout<<chain<<" "<<d<<" "<<k<<" "<<offset;
                for (double v:sums) std::cout<<" "<<v/k;
                std::cout<<"\n";
            }
        }
        if (!std::cout) throw std::runtime_error("output failed");
    }
};

int main(int argc,char** argv) {
    if (argc!=6) return 2;
    TimePairs g(12);
    g.run(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),
          std::stoi(argv[4]),std::stod(argv[5]));
}
