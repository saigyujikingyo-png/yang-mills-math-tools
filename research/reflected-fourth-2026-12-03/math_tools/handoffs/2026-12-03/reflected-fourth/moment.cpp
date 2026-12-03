// Keep the exact upstream raw 16-column observer. No edits to the original.
#include "original-bridge.hpp"
namespace {
using Vec=std::array<double,3>;
using Path=std::array<Vec,11>;
using Ledger=std::array<double,16+9+5+5*5+4+6*(1+2*7)>;
constexpr int ntfull=288;
inline double bar(const Vec& v){return (v[0]+v[1]+v[2])/3.;}
inline int wrap0(int t){return (t+ntfull)%ntfull;}
const double rootv=std::sqrt(volume);
Vec wave(const Series& obs,int start,int sign) {
    int nt=obs.size();
    Vec y{};
    for(int a=0;a<3;a++){
        const auto& u=obs[(start+sign*4+nt)%nt][a];
        const auto& F=obs[(start+(sign==1?8:-10)+nt)%nt][a];
        y[a]=rootv*(sign*F[2]-(u[0]+u[1])/64);
    }
    return y;
}
struct Arm {
    boundary::Lattice box{side,16,true};
    SlabMeasurement geom{16};
    std::vector<int> active;
    Arm(){
        for(int i=0;i<12*4*volume;i++)
            if(i>=4*volume||i%4==0)active.push_back(i);
    }
    Path read(const boundary::Field& orig,int c,int sign,uint64_t key)const{
        boundary::Field g(16*volume*4,identity);
        for(int dt=0;dt<=12;dt++)for(int v=0;v<volume;v++){
            int t=wrap0(c+sign*dt);
            for(int d=0;d<4;d++){
                if(d==0&&dt==12)continue;
                bool inv=sign<0&&d==0;
                auto u=orig[4*(wrap0(t-inv)*volume+v)+d];
                g[4*(dt*volume+v)+d]=inv?inverse(u):u;
            }
        }
        Random rng(key);
        Path p{};
        for(int draw=0;draw<11;draw++){
            if(draw){
                if(rng.uniform()<.5)for(int i:active)box.update_edge(g,i,beta,rng);
                else for(auto i=active.rbegin();i!=active.rend();++i)box.update_edge(g,*i,beta,rng);
            }
            p[draw]=wave(geom.measure(g),0,1);
        }
        return p;
    }
};
using SplitMoment=std::array<Vec,4>; // alternating square, mixed, doublet square, original square
SplitMoment moment(const Path& p,int mode) {
    SplitMoment s{};
    int pairs=0;
    for(int a=0;a<11;a++)for(int b=0;b<11;b++){
        bool keep=mode==0?a==b:mode==1?true:mode==2?b>=a+2:mode==3?b>=a+4:
                  mode==4?(a<4&&b>=7):(a==0&&b==10);
        if(!keep)continue;
        ++pairs;
        double x=bar(p[a]),y=bar(p[b]);
        for(int i=0;i<3;i++){
            double u=p[a][i]-x,v=p[b][i]-y;
            s[0][i]+=x*y;s[1][i]+=x*v+y*u;s[2][i]+=u*v;s[3][i]+=p[a][i]*p[b][i];
        }
    }
    for(auto& w:s)for(double& x:w)x/=pairs;
    return s;
}
Vec mean(const Path& p){
    Vec a{};
    for(const auto& x:p)for(int i=0;i<3;i++)a[i]+=x[i]/11;
    return a;
}
Ledger collect(const boundary::Field& field,SlabMeasurement& geom,BridgeScores& bridge,
               const Arm& arm,int index,int frame,uint64_t key,bool fixture){
    auto raw=geom.measure(field);
    bridge.prepare(field);
    Times scores(ntfull);bridge.add(field,0,1,scores);
    VRow base{};bridge.costs(scores,base);bridge.response(raw,scores,0,1,1,1,base);
    Ledger row{};
    for(int k=0;k<16;k++)row[k]=base[k];
    auto U=[&](int t){return rootv*(raw[t][0][1]+raw[t][1][1]+raw[t][2][1])/3;};
    auto words=[&](int t,int i){
        double m=rootv*raw[t][i][0],r=rootv*raw[t][i][1];
        return std::array<double,5>{m,r,r-U(t),U(t),m+r};
    };
    for(int c=0;c<ntfull;c++){
        Vec l=wave(raw,c,-1),r=wave(raw,c,1);
        Vec lo=wave(raw,wrap0(c-8),-1),ro=wave(raw,wrap0(c+8),1);
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)row[16+3*i+j]+=l[i]*r[j]/ntfull;
        for(int d=0;d<=4;d++)row[25+d]+=U(c)*U(wrap0(c+d))/(4096*ntfull);
        for(int i=0;i<3;i++){
            auto a=words(c,i),b=words(wrap0(c+8),i);
            for(int j=0;j<5;j++){
                double u=a[j],v=b[j];
                double val[5]={u*u,u*v,u*u*u*u,u*u*v*v,.5*u*(l[i]+r[i]-lo[i]-ro[i])};
                for(int k=0;k<5;k++)row[30+j*5+k]+=val[k]/(3*ntfull);
            }
        }
    }
    for(int slot=0;slot<6;slot++){
        int c=(17*frame+5*index)%48+48*slot;
        auto a=arm.read(field,c,1,key+3*slot);
        auto b=arm.read(field,c,-1,key+3*slot+1);
        auto d=arm.read(field,wrap0(c-8),-1,key+3*slot+2);
        for(int i=0;i<3;i++)if(std::max({std::abs(a[0][i]-wave(raw,c,1)[i]),
                std::abs(b[0][i]-wave(raw,c,-1)[i]),std::abs(d[0][i]-wave(raw,wrap0(c-8),-1)[i])})>1.e-11)
            throw std::runtime_error("reflected arm disagrees with original signs");
        if(fixture)for(const Path* h:{&a,&b,&d})for(const auto& v:*h)
            std::cout<<v[0]<<','<<v[1]<<','<<v[2]<<'\n';
        auto l=mean(b),r=mean(a),l8=mean(d);
        for(int i=0;i<3;i++){
            row[55]+=l[i]*r[i]/18;
            row[56]+=bar(l)*bar(r)/18;
            row[57]+=l8[i]*r[i]/18;
            row[58]+=bar(l8)*bar(r)/18;
        }
        for(int k=0;k<6;k++){
            auto s=moment(a,k),u=moment(b,k),v=moment(d,k);
            int o=59+15*k;
            row[o]+=(bar(s[3])+bar(u[3])+bar(v[3]))/18;
            for(int lag=0;lag<2;lag++){
                const auto& t=lag?v:u;
                for(int i=0;i<3;i++){
                    auto add=[&](int j,int h){return s[j][i]*t[h][i];};
                    double val[7]={add(0,0),add(1,1),add(2,2),add(0,1)+add(1,0),
                        add(0,2)+add(2,0),add(1,2)+add(2,1),add(3,3)};
                    for(int h=0;h<7;h++)row[o+1+7*lag+h]+=val[h]/18;
                }
            }
        }
    }
    return row;
}
}
int main(int argc,char** argv) {
    if(argc!=7)throw std::invalid_argument("index,frames,warmup,stride,outer,inner");
    int i=std::stoi(argv[1]),frames=std::stoi(argv[2]),warm=std::stoi(argv[3]),stride=std::stoi(argv[4]);
    bool fixture=i<0;
    if(fixture)i=1;
    Random rng(std::stoull(argv[5])+1000000007ULL*side+1000003ULL*i);
    boundary::Lattice box(side,ntfull,true);
    auto field=box.initialize(rng,i%2);
    SlabMeasurement geom(ntfull);BridgeScores bridge(ntfull);Arm arm;
    for(int j=0;j<warm;j++)box.sweep(field,beta,rng);
    std::cout<<std::setprecision(17);
    for(int frame=0;frame<frames;frame++){
        for(int j=0;j<stride;j++)box.sweep(field,beta,rng);
        auto key=std::stoull(argv[6])+1000000000000ULL*side+1000000000ULL*i+100000ULL*frame;
        auto row=collect(field,geom,bridge,arm,i,frame,key,fixture);
        if(fixture)for(const auto& s:geom.measure(field)) for(const auto& t:s)
            std::cout<<t[0]<<','<<t[1]<<','<<t[2]<<'\n';
        std::cout<<i<<','<<frame;
        for(double x:row)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
