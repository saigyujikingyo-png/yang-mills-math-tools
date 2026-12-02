// Wilson time reflection and the SU(2) vertex integral on a fixed pair of slices.
#define YM_MIXED_SLICE_LIBRARY
#include "mixed_slice_measure.cpp"

namespace paired {
using Mat = std::array<Q,4>;   // row-major matrix on unit quaternions
using Slice = std::vector<Q>;

struct Space {
    int volume;
    std::vector<std::array<int,3>> plus,minus;
    explicit Space(int l):volume(l*l*l),plus(volume),minus(volume) {
        for(int x=0;x<volume;++x) for(int axis=0,d=1;axis<3;++axis,d*=l) {
            int y=x+d*((x/d)%l==l-1?1-l:1);
            plus[x][axis]=y;
            minus[y][axis]=x;
        }
    }
};

std::vector<Slice> temporal_frame(const slice::Fields& field,const Space& grid,int first,int last) {
    const int v=grid.volume;
    Slice transporter(v,identity);
    std::vector<Slice> frames;
    for(int t=first;t<=last;++t) {
        Slice frame(3*v);
        for(int x=0;x<v;++x) for(int i=0;i<3;++i) {
            const Q& link=field[2*(4*(t*v+x)+1+i)];
            frame[3*x+i]=mul(mul(transporter[x],link),inverse(transporter[grid.plus[x][i]]));
        }
        frames.push_back(std::move(frame));
        if(t<last) for(int x=0;x<v;++x)
            transporter[x]=mul(transporter[x],field[2*(4*(t*v+x))]);
    }
    return frames;
}

double raw_bond(const Slice& a,const Slice& b,const Slice& other_a,const Slice& other_b,
                double beta) {
    double energy=0.;
    for(size_t i=0;i<a.size();++i) {
        for(int j=0;j<4;++j) energy+=(a[i][j]-other_a[i][j])*(b[i][j]-other_b[i][j]);
    }
    return .5*beta*energy;
}

Mat coupling(const Q& a,const Q& b) {
    Mat matrix{};
    for(int j=0;j<4;++j) {
        Q basis{}; basis[j]=1;
        Q column=mul(mul(a,basis),inverse(b));
        for(int i=0;i<4;++i)matrix[i][j]=column[i];
    }
    return matrix;
}
Q act(const Mat& m,const Q& x) {
    return {dot(m[0],x),dot(m[1],x),dot(m[2],x),dot(m[3],x)};
}
class GaugeWindow {
    const Space& grid;
    std::vector<Mat> forward,backward;
public:
    GaugeWindow(const Space& space,const std::vector<Mat>& initial,
                const std::vector<Mat>& change,double lambda):
        grid(space),forward(initial),backward(initial.size()) {
        for(size_t e=0;e<initial.size();++e) for(int i=0;i<4;++i)for(int j=0;j<4;++j) {
            const double v=initial[e][i][j]+lambda*change[e][i][j];
            forward[e][i][j]=v;
            backward[e][j][i]=v;
        }
    }
    Q local(const Slice& h,int x) const {
        Q sum{};
        for(int i=0;i<3;++i) {
            int y=grid.minus[x][i];
            Q high=act(forward[3*x+i],h[grid.plus[x][i]]);
            Q low=act(backward[3*y+i],h[y]);
            for(int j=0;j<4;++j)sum[j]+=high[j]+low[j];
        }
        return sum;
    }
    void sweep(Slice& h,double beta,Random& rng) const {
        for(int x=0;x<grid.volume;++x) {
            Q field=local(h,x);
            double length=std::sqrt(dot(field,field));
            if(length<1e-14)h[x]=rng.haar();
            else {
                for(double& j:field)j/=length;
                h[x]=mul(field,rng.central(beta*length));
            }
        }
    }
    double action(const Slice& h) const {
        double value=0.;
        for(int x=0;x<grid.volume;++x) for(int i=0;i<3;++i)
            value+=dot(h[x],act(forward[3*x+i],h[grid.plus[x][i]]));
        return value;
    }
};

void quenched(const Space& grid,const Slice& a,const Slice& b,const Slice& other_b,
              double beta,int windows,int warm,int count,int stride,uint64_t seed) {
    std::vector<Mat> initial(a.size()),change(a.size()),zero(a.size());
    for(size_t e=0;e<a.size();++e) {
        initial[e]=coupling(a[e],b[e]);
        change[e]=coupling(a[e],other_b[e]);
        for(int i=0;i<4;++i)for(int j=0;j<4;++j)change[e][i][j]-=initial[e][i][j];
    }
    GaugeWindow difference(grid,change,zero,0);
    Random rng(seed);
    std::vector<GaugeWindow> actions;
    std::vector<Slice> states(windows,Slice(grid.volume,identity));
    std::vector<double> score(windows);
    std::vector<int> accepted(windows-1),attempts(windows-1);
    for(int k=0;k<windows;++k) {
        actions.emplace_back(grid,initial,change,double(k)/(windows-1));
        if(seed%2) for(Q& q:states[k])q=rng.haar();
    }
    for(int sw=1;sw<=warm+count;++sw) {
        for(int k=0;k<windows;++k) {
            actions[k].sweep(states[k],beta,rng);
            score[k]=beta*difference.action(states[k]);
        }
        for(int k=sw%2;k<windows-1;k+=2) {
            if(sw>warm)++attempts[k];
            if(std::log(rng.uniform())<(score[k]-score[k+1])/(windows-1)) {
                states[k].swap(states[k+1]);
                std::swap(score[k],score[k+1]);
                if(sw>warm)++accepted[k];
            }
        }
        if(sw>warm&&(sw-warm)%stride==0) {
            std::cout<<sw-warm;
            for(double f:score)std::cout<<' '<<f;
            std::cout<<'\n';
        }
    }
    std::cout<<"# swaps";
    for(int k=0;k<windows-1;++k)std::cout<<' '<<accepted[k]<<'/'<<attempts[k];
    std::cout<<'\n';
}

void check() {
    Random rng(461729);
    Space grid(3);
    int v=grid.volume;
    slice::Box box(3,6,1,1);
    auto field=box.initial(rng,true);
    auto frames=temporal_frame(field,grid,1,5);
    auto energy=[&](int l,int r) {
        double val=0.;
        for(int e=0;e<3*v;++e)val+=dot(frames[l][e],frames[r][e]);
        return val;
    };
    auto close=[](double x,double y) {
        if(std::abs(x-y)>1e-9)throw std::runtime_error("slice exchange check");
    };
    double bond=raw_bond(frames[0],frames[1],frames[4],frames[3],1.7);
    close(2*bond,1.7*(energy(0,1)+energy(4,3)-energy(0,3)-energy(4,1)));
    auto transformed=field;
    Slice gauge(6*v);
    for(auto& q:gauge)q=rng.haar();
    // All links touched by the open strip are before the twisted temporal seam.
    for(int t=0;t<5;++t)for(int x=0;x<v;++x)for(int mu=0;mu<4;++mu){
        int e=2*(4*(t*v+x)+mu);
        int y=mu?t*v+grid.plus[x][mu-1]:(t+1)*v+x;
        slice::put(transformed,e,mul(mul(gauge[t*v+x],field[e]),inverse(gauge[y])));
    }
    for(int x=0;x<v;++x)for(int mu=1;mu<4;++mu) {
        int at=5*v+x,e=2*(4*at+mu);
        slice::put(transformed,e,mul(mul(gauge[at],field[e]),inverse(gauge[5*v+grid.plus[x][mu-1]])));
    }
    auto gauged=temporal_frame(transformed,grid,1,5);
    close(bond,raw_bond(gauged[0],gauged[1],gauged[4],gauged[3],1.7));
    Slice h(v);for(auto& q:h)q=rng.haar();
    std::vector<Mat> initial(3*v),zero(3*v);
    double trace=0.;
    for(int x=0;x<v;++x)for(int i=0;i<3;++i) {
        int e=3*x+i,y=grid.plus[x][i];
        initial[e]=coupling(frames[0][e],frames[1][e]);
        trace+=dot(h[x],mul(mul(frames[0][e],h[y]),inverse(frames[1][e])));
    }
    GaugeWindow window(grid,initial,zero,0);
    close(trace,window.action(h));
    for(int x=0;x<v;++x) {
        double prev=window.action(h);
        Q old=h[x],local=window.local(h,x);
        h[x]=rng.haar();
        close(window.action(h)-prev,dot(local,h[x])-dot(local,old));
    }
    std::cout<<"time-parallel transport, local gauge invariance, signed cuts, and every vertex heat bath passed\n";
}
}

int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="--check"){paired::check();return 0;}
    if(argc!=12) {
        std::cerr<<"L N beta fixed-outer-seed branch windows warm count stride gauge-seed outer-warm\n";
        return 2;
    }
    const int l=std::stoi(argv[1]),n=std::stoi(argv[2]),branch=std::stoi(argv[5]),
              k=std::stoi(argv[6]),warm=std::stoi(argv[7]),count=std::stoi(argv[8]),
              stride=std::stoi(argv[9]),outer_warm=std::stoi(argv[11]);
    const double beta=std::stod(argv[3]);
    const uint64_t sample=std::stoull(argv[4]),seed=std::stoull(argv[10]);
    if(n<5||l%3||beta<0||branch<0||branch>1||k<2||warm<0||count<stride||stride<1||outer_warm<0)
        throw std::invalid_argument("exchange settings");
    const int b=1;
    paired::Space grid(l);
    slice::Box box(l,n,l/3,1);
    Random rng(sample);
    auto f=box.initial(rng,sample%2);
    for(int i=0;i<outer_warm;++i)box.sweep(f,beta,rng);
    auto frames=paired::temporal_frame(f,grid,b,n-b);
    const auto& a=frames.front();const auto& other_a=frames.back();
    const auto& y=frames[1];const auto& other_y=frames[frames.size()-2];
    double j=paired::raw_bond(a,y,other_a,other_y,beta);
    std::cout<<std::setprecision(11)<<"# L "<<l<<" N "<<n<<" beta "<<beta<<" outer "<<sample
             <<" branch "<<branch<<" windows "<<k<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" seed "<<seed<<" outerwarm "<<outer_warm<<" Jraw "<<j
             <<" plaquette "<<box.action(f)/(6*n*grid.volume)<<'\n';
    paired::quenched(grid,branch?other_a:a,branch?other_y:y,branch?y:other_y,
                     beta,k,warm,count,stride,seed);
}
