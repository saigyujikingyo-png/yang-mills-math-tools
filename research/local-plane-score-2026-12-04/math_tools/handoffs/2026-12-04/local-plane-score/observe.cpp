// Ordinary periodic Wilson action, original heat bath and signed same-parent arms.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"
#include <cstdint>

namespace {
using boundary::Field;
using boundary::Lattice;
using U64=std::uint64_t;
constexpr int period=288, span=14;
constexpr double beta=2.299188;
constexpr std::array<double,3> c={1./256,-44./256,1.};
int time_at(int t) { return (t+period)%period; }
U64 mix(U64 x) {
    x+=0x9e3779b97f4a7c15ULL;
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
template<size_t N> void emit(const std::array<double,N>& a) {
    std::cout.write(reinterpret_cast<const char*>(a.data()),a.size()*sizeof(double));
}
struct Geometry {
    int l,area,v;
    double sqrt_v;
    std::vector<std::array<int,3>> next;
    explicit Geometry(int side):l(side),area(l*l),v(l*area),sqrt_v(std::sqrt(v)),next(v) {
        for(int x=0;x<v;++x) for(int d=0,stride=1;d<3;++d,stride*=l)
            next[x][d]=x+stride*(x/stride%l==l-1 ? 1-l : 1);
    }
    int index(int t,int x,int axis) const { return 4*(time_at(t)*v+x)+1+axis; }
    const Q& edge(const Field& f,int t,int x,int axis) const { return f[index(t,x,axis)]; }
    double face(const Field& f,int t,int x,int i,int j) const {
        return dot(mul(edge(f,t,x,i),edge(f,t,next[x][i],j)),
                   mul(edge(f,t,x,j),edge(f,t,next[x][j],i)));
    }
    double rect(const Field& f,int t,int x,int i,int j) const {
        int a=next[x][i],b=next[a][i],s=next[x][j];
        Q lhs=mul(mul(edge(f,t,x,i),edge(f,t,a,i)),edge(f,t,b,j));
        Q rhs=mul(mul(edge(f,t,x,j),edge(f,t,s,i)),edge(f,t,next[s][i],i));
        return dot(lhs,rhs);
    }
    // One genuine, free z link at a time: conditional mean I2/I1 of its Wilson staple.
    double magnetic(const Lattice& box,const Field& f,int t) const {
        std::vector<Q> mean(v);
        for(int x=0;x<v;++x) {
            Q staple=box.edge_staple(f,index(t,x,2));
            double norm=std::sqrt(dot(staple,staple));
            if(norm==0) continue;
            double k=beta*norm,r=0;
            for(int j=48;j>=1;--j) r=k/(2*(j+1)+k*r);
            for(int a=0;a<4;++a) mean[x][a]=staple[a]*(r/norm);
        }
        double s=0;
        for(int x=0;x<v;++x) for(int i=0;i<2;++i) {
            int xd=next[x][i],xz=next[x][2];
            const auto &lo=edge(f,t,x,i),&hi=edge(f,t,xz,i);
            double left=dot(mul(lo,mean[xd]),mul(edge(f,t,x,2),hi));
            double right=dot(mul(lo,edge(f,t,xd,2)),mul(mean[x],hi));
            s+=(i==0 ? 1. : -1.)*(left+right)/2;
        }
        return s/sqrt_v;
    }
    // Return plane averages g1,g2,b,orientation and single-site products before averaging.
    std::array<double,7> plane(const Field& f,int t,int z) const {
        std::array<double,7> row{};
        for(int a=0;a<area;++a) {
            int x=z*area+a, y=next[x][2], w=next[y][2];
            double g1=(face(f,t,y,0,2)-face(f,t,y,1,2))/2;
            double g2=(rect(f,t,y,0,1)*rect(f,t,w,0,1)-rect(f,t,y,1,0)*rect(f,t,w,1,0))/2;
            double b=(rect(f,t,x,0,1)-rect(f,t,x,1,0))/2;
            std::array<double,7> terms={g1,g2,b,double((b>0)-(b<0)),g1*g1,g1*g2,g2*g2};
            for(size_t j=0;j<row.size();++j) row[j]+=terms[j]/area;
        }
        return row;
    }
    void sweep_slab(const Lattice& box,Field& f,int t,int z,Random& rng) const {
        for(int h=-span;h<span;++h) for(int x=0;x<v;++x) {
            int e=4*(time_at(t+h)*v+x);
            box.update_edge(f,e,beta,rng);
            if(h!=-span && (h!=0 || x/area!=z))
                for(int direction=1;direction<=3;++direction) box.update_edge(f,e+direction,beta,rng);
        }
    }
    void check_pins(const Field& a,const Field& b,int t,int z) const {
        for(int x=0;x<v;++x) for(int d=0;d<3;++d)
            for(int h:{-span,0,span}) {
                if(h==0 && x/area!=z) continue;
                if(edge(a,t+h,x,d)!=edge(b,t+h,x,d)) throw std::runtime_error("released pinned link");
            }
    }
    std::array<double,4> arm(const Lattice& box,const Field& root,Field& work,int t,int z,U64 seed) const {
        for(int h=-span;h<=span;++h) {
            int e=4*time_at(t+h)*v;
            std::copy_n(root.begin()+e,4*v,work.begin()+e);
        }
        std::array<double,4> total{};
        Random rng(seed);
        for(int sweep=1;sweep<=8;++sweep) {
            sweep_slab(box,work,t,z,rng);
            if(sweep<4 || sweep%2) continue;
            for(int j=1;j<=3;++j) for(int k=0;k<2;++k) {
                int h=j*(k?4:1);
                total[k]+=c[j-1]*(magnetic(box,work,t+h)+magnetic(box,work,t-h))/6;
            }
            auto sites=plane(work,t,z);
            for(int i=0;i<2;++i) total[2+i]+=sites[i]/3;
        }
        check_pins(root,work,t,z);
        return total;
    }
    void frame(const Lattice& box,const Field& f,int chain,int fr) const {
        auto id=paired::field_id(f);
        emit(std::array<double,2>{double(id[0]),double(id[1])});
        std::array<double,period> m{};
        for(int t=0;t<period;++t) m[t]=magnetic(box,f,t);
        std::array<double,11> raw{};
        for(int t=0;t<period;++t) {
            std::array<double,7> avg{};
            for(int z=0;z<l;++z) {
                auto p=plane(f,t,z);
                for(size_t i=0;i<avg.size();++i) avg[i]+=p[i]/l;
            }
            for(int k=0;k<2;++k) {
                double plus=0,minus=0;
                for(int j=1;j<=3;++j) {
                    int h=j*(k?4:1);
                    plus+=c[j-1]*m[time_at(t+h)]; minus+=c[j-1]*m[time_at(t-h)];
                }
                raw[k*4]+=plus*minus/period;
                for(int i=0;i<3;++i) raw[k*4+1+i]+=(plus+minus)*avg[i]/(2*period);
            }
            for(int i=0;i<3;++i) raw[8+i]+=avg[4+i]/period;
        }
        emit(raw);
        Field work=f;
        for(int i=0;i<4;++i) {
            int t=(chain+fr)%72+72*i,z=(chain+2*fr+i)%l;
            auto p=plane(f,t,z);
            emit(std::array<double,2>{p[2],p[3]});
            for(int leg:{0,1}) emit(arm(box,f,work,t,z,mix(573501421811307ULL+
                paired::stream_offset(l,chain)+1000*fr+2*i+leg)));
        }
    }
    void fixture() const {
        Lattice box(l,period,true); Random rng(337029);
        auto f=box.initialize(rng,true), transformed=f,swapped=f;
        std::vector<Q> h(period*v);
        for(auto& q:h) q=rng.haar();
        for(int t=0;t<period;++t) for(int x=0;x<v;++x) {
            int s=t*v+x,swap=(x/area)*area+(x%l)*l+(x/l)%l;
            for(int d=0;d<4;++d) {
                int target=d ? t*v+next[x][d-1] : time_at(t+1)*v+x;
                transformed[4*s+d]=mul(mul(h[s],f[4*s+d]),inverse(h[target]));
                swapped[4*s+d]=f[4*(t*v+swap)+(d==1?2:(d==2?1:d))];
            }
        }
        for(int z=0;z<l;++z) {
            auto a=plane(f,0,z),b=plane(transformed,0,z),r=plane(swapped,0,z);
            for(size_t i=0;i<a.size();++i) {
                double sign=i<4 ? -1.:1.;
                if(std::abs(a[i]-b[i])>2e-12 || std::abs(a[i]-sign*r[i])>2e-12)
                    throw std::runtime_error("local gauge or axis fixture");
            }
        }
        double m=magnetic(box,f,1);
        if(std::abs(m-magnetic(box,transformed,1))>2e-11 || std::abs(m+magnetic(box,swapped,1))>2e-11)
            throw std::runtime_error("magnetic gauge or axis fixture");
        double by_plane=0,by_face=0;
        for(int z=0;z<l;++z) by_plane+=plane(f,0,z)[0]/l;
        for(int x=0;x<v;++x) by_face+=(face(f,0,x,0,2)-face(f,0,x,1,2))/(2*v);
        if(std::abs(by_plane-by_face)>2e-12) throw std::runtime_error("translated face normalization");
        transformed=f;
        sweep_slab(box,transformed,0,0,rng);check_pins(f,transformed,0,0);
    }
};
}
#ifndef LOCAL_PLANE_SCORE_NO_MAIN
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="--fixture") {
        for(int l:{4,6}) Geometry(l).fixture();
        return 0;
    }
    if(argc!=6) return 2;
    int l=std::stoi(argv[1]),ch=std::stoi(argv[2]),warm=std::stoi(argv[3]);
    int stride=std::stoi(argv[4]),frames=std::stoi(argv[5]);
    if((l!=4 && l!=6) || ch<0 || ch>=16 || warm<0 || stride<1 || frames<1) return 2;
    Geometry geo(l);Lattice box(l,period,true);
    Random rng(861962773093901ULL+paired::stream_offset(l,ch));
    auto f=box.initialize(rng,ch%2);
    for(int i=0;i<warm;++i) box.sweep(f,beta,rng);
    for(int fr=0;fr<frames;++fr) {
        for(int i=0;i<stride;++i) box.sweep(f,beta,rng);
        geo.frame(box,f,ch,fr);
    }
    return std::cout.good()?0:3;
}
#endif
