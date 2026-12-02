// Six-translation star estimates on four disjoint Wilson slabs of the expanded torus.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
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

namespace sixstar {
using frozen::Q;
using frozen::Random;
using frozen::dot;
using frozen::identity;
using frozen::inverse;
using frozen::mul;
using frozen::orbit::Arm;
using frozen::orbit::FixedPin;
using frozen::orbit::Spatial;
using frozen::slice::Fields;
using frozen::slice::put;
constexpr int side = 6, volume = side*side*side, width = 4, period = 16;
constexpr int stages = 128, records = 12;
constexpr double beta = 2.299188;
using Face = std::array<int,4>;
using PairPath = std::array<int,3>;
using Pins = std::array<FixedPin,side>;

int move_x(int site, int by) {
    return site-site%side+frozen::slice::mod(site%side+by,side);
}
int edge(int time, int site, int dir) { return 2*(4*(time*volume+site)+dir); }

// The existing three-label torus accepts only step L/3. The physical six-label
// geometry below permits an independently specified integer temporal seam.
class AxialCircle {
    std::vector<Face> faces;
    std::vector<std::array<PairPath,6>> incident;
public:
    explicit AxialCircle(int shift): incident(4*period*volume) {
        std::vector<int> counts(incident.size());
        auto head = [shift](int at, int dir) {
            const int t=at/volume, x=at%volume;
            if (!dir) return t+1==period ? move_x(x,shift) : at+volume;
            const int stride=dir==1?1:(dir==2?side:side*side);
            return at+stride*((x/stride)%side==side-1?1-side:1);
        };
        for (int at=0; at<period*volume; ++at) for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
            if (head(head(at,i),j)!=head(head(at,j),i)) throw std::logic_error("Wilson face does not close");
            const Face p{2*(4*at+i),2*(4*head(at,i)+j),2*(4*head(at,j)+i)+1,2*(4*at+j)+1};
            faces.push_back(p);
            for(int h=0;h<4;++h) {
                int e=p[h], a=p[(h+1)%4], b=p[(h+2)%4], c=p[(h+3)%4];
                incident[e/2].at(counts[e/2]++)=(e&1)?PairPath{a,b,c}:PairPath{c^1,b^1,a^1};
            }
        }
        if (!std::all_of(counts.begin(),counts.end(),[](int c){return c==6;})) throw std::logic_error("Wilson degree");
    }
    Fields initial(Random& rng, bool hot) const {
        Fields field(2*incident.size(),identity);
        if(hot) for(size_t e=0;e<field.size();e+=2) put(field,e,rng.haar());
        return field;
    }
    double action(const Fields& field) const {
        double sum=0;
        for(const Face& p:faces) sum+=mul(mul(field[p[0]],field[p[1]]),mul(field[p[2]],field[p[3]]))[0];
        return sum;
    }
    void sweep(Fields& field,Random& rng) const {
        for(size_t e=0;e<incident.size();++e) {
            Q h{};
            for(const auto& p:incident[e]) {
                Q q=mul(mul(field[p[0]],field[p[1]]),field[p[2]]);
                for(int c=0;c<4;++c) h[c]+=q[c];
            }
            const double length=std::sqrt(dot(h,h));
            if(length==0) put(field,2*e,rng.haar());
            else {
                for(double& v:h) v/=length;
                put(field,2*e,mul(h,rng.central(beta*length)));
            }
        }
    }
};

Fields extract(const Fields& circle, int origin, int seam, int shift) {
    Fields result(8*(width+1)*volume,identity);
    for(int t=0;t<=width;++t) {
        const int absolute=origin+t, src_time=absolute%period, displacement=shift+(absolute/period)*seam;
        for(int x=0;x<volume;++x) for(int d=0;d<4;++d) {
            if(d||t<width) put(result,edge(t,x,d),circle[edge(src_time,move_x(x,displacement),d)]);
        }
    }
    return result;
}

Pins endpoints(const Arm& arm,const Fields& raw) {
    Pins pins;
    Fields moved=raw;
    for(int g=0;g<side;++g) {
        for(int x=0;x<volume;++x) for(int d=1;d<4;++d)
            put(moved,edge(0,x,d),raw[edge(0,move_x(x,g),d)]);
        pins[g]=arm.pin(moved,0,0);
    }
    return pins;
}
Spatial center(const Pins& pins) {
    Spatial mean(pins[0].links.size());
    for(size_t i=0;i<mean.size();++i) for(int c=0;c<4;++c) {
        std::array<double,side> values;
        for(int g=0;g<side;++g) values[g]=pins[g].links[i][c];
        std::sort(values.begin(),values.end());
        double sum=0;
        for(double v:values) sum+=v;
        mean[i][c]=sum/side;
    }
    return mean;
}
void midpoint(Spatial& pin,const Spatial& from,const Spatial& to,int stage,int count) {
    const double offset=double(2*stage+1-count)/(2*count);
    for(size_t i=0;i<pin.size();++i) for(int c=0;c<4;++c)
        pin[i][c]=std::fma(offset,to[i][c]-from[i][c],.5*(from[i][c]+to[i][c]));
}
double protocol(const Arm& arm,Fields& field,const Spatial& from,const Spatial& to,
                int count,Random& rng,std::vector<Fields>* trace=nullptr) {
    Spatial delta=to, pin=from;
    for(size_t i=0;i<delta.size();++i) for(int c=0;c<4;++c) delta[i][c]-=from[i][c];
    if(trace) trace->push_back(field);
    double work=.5*arm.score(field,delta);
    for(int j=0;j<count;++j) {
        midpoint(pin,from,to,j,count);
        arm.install_pin(field,pin);
        arm.sweep(field,rng.uniform()<.5,rng);
        work+=(j+1==count?.5:1.)*arm.score(field,delta);
        if(trace) trace->push_back(field);
    }
    arm.install_pin(field,to);
    return work/count;
}
std::array<double,side> observe(const Arm& arm,Fields field,Random& rng) {
    const Pins pins=endpoints(arm,field);
    const Spatial common=center(pins);
    arm.rotate_temporals(field,pins[0]);
    arm.install_pin(field,pins[0].links);
    std::array<double,side> log_weight;
    log_weight[0]=-protocol(arm,field,pins[0].links,common,stages,rng);
    for(int g=1;g<side;++g) {
        Fields branch=field;
        log_weight[g]=protocol(arm,branch,common,pins[g].links,stages,rng);
    }
    return log_weight;
}

double geometry_check(Random& rng, Arm& arm) {
    double error=arm.check(rng,side,width);
    for(int seam=0;seam<=3;++seam) {
        AxialCircle box(seam);
        auto source=box.initial(rng,true);
        const double original=box.action(source);
        if(seam==0||seam==2) {
            frozen::slice::Box reference(side,period,2,seam?1:0);
            error=std::max(error,std::abs(original-reference.action(source)));
        }
        for(int parity:{-1,1}) {
            auto root=parity>0?source:frozen::orbit::source_axes(source,side,period,{-1,1,false});
            for(int origin=0;origin<period;++origin) {
                double sum=0;
                for(int i=0;i<4;++i) {
                    auto part=extract(root,origin+width*i,parity*seam,(origin+2*i)%side);
                    sum+=arm.action(part)+arm.magnetic_boundary(part,0);
                }
                error=std::max(error,std::abs(original-sum));
            }
        }
    }
    return error;
}
double protocol_check(Random& rng, Arm& arm) {
    auto field=extract(AxialCircle(1).initial(rng,true),15,1,3);
    auto pins=endpoints(arm,field);
    auto hub=center(pins);
    std::rotate(pins.begin(),pins.begin()+1,pins.end());
    if(hub!=center(pins)) throw std::logic_error("center changed on cyclic relabeling");
    std::rotate(pins.begin(),pins.end()-1,pins.end());
    const auto& from=pins[0].links;
    arm.rotate_temporals(field,pins[0]);
    arm.install_pin(field,from);
    constexpr int count=5;
    std::vector<Fields> path;
    const double work=protocol(arm,field,from,hub,count,rng,&path);
    auto energy=[&](Fields state,const Spatial& pin) {
        arm.install_pin(state,pin);
        return beta*arm.action(state);
    };
    Spatial mid=from, reversed=from;
    double balance=energy(path.back(),hub)-energy(path.front(),from), back_work=0;
    for(int j=0;j<count;++j) {
        midpoint(mid,from,hub,j,count);
        midpoint(reversed,hub,from,count-1-j,count);
        if(mid!=reversed) throw std::logic_error("reversed path midpoint differs");
        balance+=energy(path[j],mid)-energy(path[j+1],mid);
        back_work+=(energy(path[j],from)-energy(path[j],hub)
                   +energy(path[j+1],from)-energy(path[j+1],hub))/(2*count);
    }
    return std::max(std::abs(work-balance),std::abs(work+back_work));
}
void run(int seam,int chain) {
    if(seam<0||seam>3||chain<0||chain>=8) throw std::invalid_argument("seam 0..3, chain 0..7");
    const std::uint64_t seed=8506413093811ULL+22390663ULL*seam+802381ULL*chain;
    Random outer(seed), labels(seed+96341879), inner(seed+183975811);
    AxialCircle box(seam);
    Arm arm(side,width,beta);
    auto source=box.initial(outer,chain%2);
    const int warm=512*(1+(chain>=4));
    std::cout<<std::setprecision(17)<<"# side "<<side<<" period "<<period<<" width "<<width
             <<" beta "<<beta<<" seam "<<seam<<" chain "<<chain<<" seed "<<seed
             <<" warm "<<warm<<" stride 12 records "<<records<<" stages "<<stages<<'\n'
             <<"root,origin,twist,plaquette";
    for(int i=0;i<4;++i) {
        std::cout<<",shift"<<i;
        for(int g=0;g<side;++g) std::cout<<",w"<<i<<'_'<<g;
    }
    std::cout<<std::endl;
    for(int j=0;j<warm;++j) box.sweep(source,outer);
    for(int rec=0;rec<records;++rec) {
        for(int j=0;j<12;++j) box.sweep(source,outer);
        int origin=int(period*labels.uniform());
        int twist=(seam==1||seam==2) && labels.uniform()<.5 ? -seam : seam;
        Fields reflected;
        if(twist<0) reflected=frozen::orbit::source_axes(source,side,period,{-1,1,false});
        const Fields& root=twist<0?reflected:source;
        std::cout<<rec<<','<<origin<<','<<twist<<','<<box.action(source)/(6.*period*volume);
        for(int i=0;i<4;++i) {
            const int shift=int(side*labels.uniform());
            const auto logs=observe(arm,extract(root,origin+i*width,twist,shift),inner);
            std::cout<<','<<shift;
            for(double w:logs) std::cout<<','<<w;
        }
        std::cout<<std::endl;
    }
}
}

int main(int argc,char** argv) {
    if(argc==2&&std::string(argv[1])=="check") {
        frozen::Random rng(13841029);
        frozen::orbit::Arm arm(sixstar::side,sixstar::width,sixstar::beta);
        double geometry=sixstar::geometry_check(rng,arm), path=sixstar::protocol_check(rng,arm);
        std::cout<<std::setprecision(17)<<geometry<<" "<<path<<'\n';
        return geometry>1e-9||path>1e-8;
    }
    if(argc==4&&std::string(argv[1])=="run") {
        sixstar::run(std::stoi(argv[2]),std::stoi(argv[3]));
        return 0;
    }
    throw std::invalid_argument("check | run seam chain");
}
