// Original Wilson links, all six oriented height-two rectangles and both arms.
#include "cyclic-source.hpp"

namespace {
using boundary::Field;
constexpr double root=8., low=.2402907280;
constexpr int colors=6;
using Data=std::array<double,10>;
struct Edge {
    Q force{};
    double spatial=0., rate=0.;
};
struct Arms {
    double past=0., future=0.;
};
using TimeScores=std::vector<std::array<Arms,colors>>;

class Measure {
    int period;
    std::vector<std::array<int,4>> up, down;
    std::vector<std::array<Edge,3>> edges;
    SlabMeasurement source;
    int wrap(int t) const { return (t+period)%period; }

    // The coefficient of every raw link is obtained by cutting the oriented
    // six-edge product at that link. A reversed occurrence conjugates the link.
    void rectangle(const Field& f, int s, int i, int k, double sign) {
        int a=up[s][i], b=up[s][k];
        std::array<int,6> idx={4*s+i,4*a+k,4*up[a][k]+k,4*up[b][k]+i,4*b+k,4*s+k};
        std::array<Q,6> u;
        std::array<Q,7> prefix;
        prefix[0]=identity;
        for(int j=0;j<6;++j) {
            u[j]=j<3 ? f[idx[j]] : inverse(f[idx[j]]);
            prefix[j+1]=mul(prefix[j],u[j]);
        }
        Q suffix=identity;
        for(int j=5;j>=0;--j) {
            Q q=mul(suffix,prefix[j]);
            if(j<3) q=inverse(q);
            Q& g=edges[idx[j]/4][idx[j]%4-1].force;
            for(int d=0;d<4;++d) g[d]+=sign*q[d]/3;
            suffix=mul(u[j],suffix);
        }
    }

    Q pin(const Field& f,int s,int k,int i,bool next) const {
        if(next) return mul(mul(f[4*s+i],f[4*up[s][i]+k]),inverse(f[4*up[s][k]+i]));
        int r=down[s][i];
        return mul(mul(inverse(f[4*r+i]),f[4*r+k]),f[4*up[r][k]+i]);
    }

    void prepare(const Field& f) {
        std::fill(edges.begin(),edges.end(),std::array<Edge,3>{});
        for(int s=0;s<period*volume;++s) for(int a=0;a<3;++a) {
            int i=a+1, j=(a+1)%3+1, k=(a+2)%3+1;
            rectangle(f,s,i,k,1.);
            rectangle(f,s,j,k,-1.);
        }
        for(int s=0;s<period*volume;++s) for(int k=1;k<=3;++k) {
            Q h{};
            for(int i=1;i<=3;++i) if(i!=k) for(bool forward:{false,true}) {
                Q term=pin(f,s,k,i,forward);
                for(int j=0;j<4;++j) h[j]+=term[j];
            }
            Edge& e=edges[s][k-1];
            double p=dot(f[4*s+k],e.force);
            for(int j=0;j<4;++j) e.force[j]=beta*(p*f[4*s+k][j]-e.force[j])/root;
            e.spatial=3*p/root+dot(e.force,h);
            e.rate=low+.019*std::max(0.,dot(h,h)-1./64-1e-9);
        }
    }

    void scores(const Field& f,TimeScores& values,int first,int step,Data* costs) const {
        for(int t=first;t<period;t+=step) for(int site=0;site<volume;++site) {
            int s=t*volume+site;
            int coord[3]={site%side,site/side%side,site/(side*side)};
            for(int a=0;a<3;++a) {
                int k=(a+2)%3+1;
                const Edge& edge=edges[s][k-1];
                double m=dot(edge.force,pin(f,s,k,0,false));
                double p=dot(edge.force,pin(f,s,k,0,true));
                int color=2*a+(coord[a]+coord[(a+1)%3])%2;
                values[t][color].past+=edge.spatial+2*m;
                values[t][color].future+=edge.spatial+2*p;
                if(costs) {
                    double minus=edges[down[s][0]][k-1].rate;
                    double plus=edges[up[s][0]][k-1].rate;
                    double inverse_rate=(1/minus+1/plus)/2;
                    double z=edge.spatial+m+p;
                    double unit=z*z/(period*colors);
                    (*costs)[7]+=(inverse_rate-1)*unit;
                    (*costs)[8]+=(1/low-inverse_rate)*unit;
                }
            }
        }
    }

    void pairs(const Series& m,const TimeScores& scores,int offset,int step,int draws,
               double weight,Data& out) const {
        auto mean=[&](int t) {
            const auto& v=m[wrap(t)];
            return root*(v[0][1]+v[1][1]+v[2][1])/3;
        };
        double unit=weight*step/period;
        for(int t=offset;t<period;t+=step) {
            for(int lag=0;lag<=4;++lag) {
                int a=lag/2,b=lag-a;
                out[lag]+=unit*(mean(t-a)*mean(t+b)+mean(t-b)*mean(t+a))/2;
            }
            for(int h=0;h<colors;++h) {
                const auto& s=scores[t][h];
                auto get=[&](int delta)->const Features& {return m[wrap(t+delta)][h/2];};
                auto j=[&](int delta){return (get(delta)[0]+get(delta)[1])/64;};
                const double right=root*(get(2)[2]-j(1));
                const double left=root*(-get(-4)[2]-j(-1));
                const double c=unit/(2*draws*colors);
                out[5]+=c*(mean(t+1)*s.past+mean(t-1)*s.future);
                out[6]+=c*(right*s.past+left*s.future);
            }
        }
    }

public:
    explicit Measure(int nt):period(nt),up(nt*volume),down(nt*volume),edges(nt*volume),source(nt) {
        for(int s=0;s<nt*volume;++s) for(int d=0;d<4;++d) {
            int step=std::array<int,4>{volume,1,side,side*side}[d];
            int size=d ? side : nt, pos=(s/step)%size;
            up[s][d]=s+step*(pos==size-1 ? 1-size : 1);
            down[s][d]=s+step*(pos ? -1 : size-1);
        }
    }

    std::array<Data,2> frame(const Field& original,const boundary::Lattice& box,
                             int first,int draws,uint64_t seed,bool fixture) {
        prepare(original);
        if(fixture) for(const auto& site:edges) for(const auto& e:site) {
            std::array<double,6> values={e.force[0],e.force[1],e.force[2],e.force[3],
                                         e.spatial,e.rate};
            std::cout.write(reinterpret_cast<const char*>(values.data()),sizeof(values));
        }
        const Series raw=source.measure(original);
        TimeScores full(period);
        std::array<Data,2> result{};
        scores(original,full,0,1,&result[0]);
        for(const auto& layer:full) for(auto s:layer) {
            double z=(s.past+s.future)/2;
            result[0][9]+=z*z/(period*colors);
        }
        result[0][7]+=result[0][9];
        pairs(raw,full,0,1,1,1.,result[0]);
        for(int k=7;k<10;++k) result[1][k]=result[0][k];
        for(int offset=first;offset<width;offset+=2) {
            Field f=original;
            Series means=raw;
            TimeScores sums=full;
            std::deque<Random> rng;
            for(int b=0;b<period/width;++b) rng.emplace_back(seed+1000*offset+b);
            for(int draw=1;draw<draws;++draw) {
                for(int b=0;b<period/width;++b) for(int i=0;i<width;++i) {
                    int t=wrap(offset+b*width+i);
                    for(int x=0;x<volume;++x) for(int d=0;d<4;++d)
                        if(i||d==0) box.update_edge(f,4*(t*volume+x)+d,beta,rng[b]);
                }
                auto v=source.measure(f);
                for(int t=0;t<period;++t) for(int a=0;a<3;++a) for(int j=0;j<3;++j)
                    means[t][a][j]+=v[t][a][j];
                scores(f,sums,offset,width,nullptr);
            }
            if(fixture) for(int t=offset;t<period;t+=width) for(int x=0;x<volume;++x)
                for(int d=1;d<4;++d) if(f[4*(t*volume+x)+d]!=original[4*(t*volume+x)+d])
                    throw std::logic_error("a cut edge moved");
            for(auto& time:means) for(auto& direction:time) for(auto& value:direction) value/=draws;
            pairs(means,sums,offset,width,draws,.5,result[1]);
        }
        return result;
    }
};
}

int main(int argc,char** argv) {
    if(argc!=8) throw std::invalid_argument("chain frames warmup stride draws outer inner");
    int id=std::stoi(argv[1]), frames=std::stoi(argv[2]), warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]), draws=std::stoi(argv[5]);
    bool fixture=id<0;
    int period=fixture ? 32 : 224, chain=fixture ? -id-1 : id;
    if(frames<1||warm<0||stride<1||draws<1) throw std::invalid_argument("schedule");
    Random rng(std::stoull(argv[6])+1000003ULL*chain);
    boundary::Lattice box(side,period,true);
    auto field=box.initialize(rng,chain%2!=0);
    Measure measure(period);
    for(int i=0;i<warm;++i) box.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int n=0;n<frames;++n) {
        for(int i=0;i<stride;++i) box.sweep(field,beta,rng);
        if(fixture) std::cout.write(reinterpret_cast<const char*>(field.data()),field.size()*sizeof(Q));
        auto data=measure.frame(field,box,(chain+n)%2,draws,
                                std::stoull(argv[7])+1000000000ULL*chain+100000ULL*n,fixture);
        std::cout<<chain<<','<<n;
        for(const auto& row:data) for(double x:row) std::cout<<','<<x;
        std::cout<<'\n';
    }
}
