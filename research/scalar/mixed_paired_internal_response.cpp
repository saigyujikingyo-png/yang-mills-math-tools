// Mixed boundary susceptibility on a Wilson slab with two candidates at each end.
#define main original_su2_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main
#include <fstream>

namespace response {
using Field=std::vector<Q>;
constexpr double beta=2.299188;

// E[sum of the six unweighted incident plaquettes | all other links].
class SpinMean {
    static constexpr int n=32768;
    double c;
    std::array<double,n+1> value{},derivative{};
public:
    explicit SpinMean(double coupling):c(coupling){
        if(c==0)return;
        for(int i=1;i<=n;++i){
            double r=6.*i/n,k=c*r;
            double a=std::cyl_bessel_i(2,k)/std::cyl_bessel_i(1,k);
            value[i]=r*a;
            derivative[i]=a+k*(1-a*a-3*a/k);
        }
    }
    double operator()(double r)const{
        double x=std::min(6.,r)*(n/6.);
        int i=std::min(n-1,int(x));double u=x-i,om=1-u;
        return om*om*((1+2*u)*value[i]+u*(6./n)*derivative[i])
             +u*u*((3-2*u)*value[i+1]-om*(6./n)*derivative[i+1]);
    }
};

struct Route {std::array<int,3> path;int group;};
struct Incidence {std::array<Route,8> route{};int count=0;};
struct Plaq {Loop loop;int group;};
struct Seams {std::array<double,4> raw{},mean{};};

class Bridge {
    const int l,h,v,interior,planes,ngroups,space_edges;
    std::array<double,5> weight;
    std::vector<Incidence> graph;
    std::vector<Plaq> faces;
    std::vector<std::array<int,2>> vertices;
    std::vector<int> bulk;
    std::array<std::array<std::vector<int>,2>,4> side;
    int space(int plane,int x,int dir)const{return 3*(plane*v+x)+dir;}
    int time(int layer,int x)const{return space_edges+layer*v+x;}
    int plus(int x,int d)const{
        int step=d==0?1:d==1?l:l*l;return x+step*((x/step)%l==l-1?1-l:1);
    }
    int color(int x)const{return (x%l+(x/l)%l+x/(l*l))%2;}
    static Q read(const Field& f,int label){return label>0?f[label-1]:inverse(f[-label-1]);}
    void attach(Loop loop,int group){
        faces.push_back({loop,group});
        for(int i=0;i<4;++i){
            auto& dest=graph[std::abs(loop[i])-1];
            if(dest.count>=8)throw std::logic_error("more than eight incident plaquettes");
            int a=loop[(i+1)%4],b=loop[(i+2)%4],c=loop[(i+3)%4];
            auto path=loop[i]>0?std::array<int,3>{-c,-b,-a}:std::array<int,3>{a,b,c};
            dest.route[dest.count++]={path,group};
        }
    }
    void electric(int layer,int lo,int hi,int group){
        for(int x=0;x<v;++x){
            int e=time(layer,x);
            vertices[e]={lo*v+x,hi*v+x};
            if(group==0)bulk.push_back(e);else side[group-1][color(x)].push_back(e);
            for(int d=0;d<3;++d){
                int xp=plus(x,d);
                attach({e+1,space(hi,x,d)+1,-time(layer,xp)-1,-space(lo,x,d)-1},group);
            }
        }
    }
    template<bool weighted> Q staple(const Field& f,int e)const{
        Q sum{};
        const auto& inc=graph[e];
        for(int i=0;i<inc.count;++i){
            const auto& r=inc.route[i];
            Q p=mul(mul(read(f,r.path[0]),read(f,r.path[1])),read(f,r.path[2]));
            if constexpr(weighted){for(int j=0;j<4;++j)sum[j]+=weight[r.group]*p[j];}
            else{for(int j=0;j<4;++j)sum[j]+=p[j];}
        }
        return sum;
    }
    static void draw(Q& edge,Q H,double r,double coupling,Random& random){
        if(r==0){edge=random.haar();return;}
        for(double& z:H)z/=r;
        edge=mul(H,random.central(coupling*r));
    }
public:
    Bridge(int size,int steps,double s=.5,double t=.5):l(size),h(steps),v(l*l*l),
        interior(h-1),planes(interior+4),ngroups(h+2),space_edges(3*v*planes),
        weight{1,1-s,s,1-t,t},graph(space_edges+ngroups*v),vertices(graph.size()){
        if(l<4||l%2||h<2)throw std::invalid_argument("even L>=4, h>=2 required");
        for(int p=0;p<planes;++p)for(int x=0;x<v;++x)for(int d=0;d<3;++d){
            int e=space(p,x,d);vertices[e]={p*v+x,p*v+plus(x,d)};
            if(p>=interior)continue;
            bulk.push_back(e);
            for(int j=d+1;j<3;++j)
                attach({e+1,space(p,plus(x,d),j)+1,-space(p,plus(x,j),d)-1,-space(p,x,j)-1},0);
        }
        for(int j=0;j<h-2;++j)electric(j,j,j+1,0);
        for(int a=0;a<4;++a)
            electric(h-2+a,a<2?interior+a:interior-1,a<2?0:interior+a,a+1);
        if(int(faces.size())!=3*v*(2*h+1)||int(bulk.size())!=(4*h-5)*v)
            throw std::logic_error("wrong interior face/link count");
    }
    Field initialize(Random& rng,bool hot,const Field& ends)const{
        if(int(ends.size())!=12*v)throw std::invalid_argument("incorrect boundary size");
        Field f(graph.size(),identity);
        if(hot){
            for(int e:bulk)f[e]=rng.haar();
            for(const auto& branch:side)for(const auto& half:branch)for(int e:half)f[e]=rng.haar();
        }
        std::copy(ends.begin(),ends.end(),f.begin()+3*v*interior);
        return f;
    }
    void bulk_update(Field& f,Random& rng)const{
        for(int e:bulk){Q H=staple<true>(f,e);draw(f[e],H,std::sqrt(dot(H,H)),beta,rng);}
    }
    template<bool measure> Seams seam_update(Field& f,std::array<Random,4>& rng,const SpinMean& mean)const{
        Seams out;
        for(int a=0;a<4;++a)for(int p=0;p<2;++p)for(int e:side[a][p]){
            Q H=staple<false>(f,e);double r=std::sqrt(dot(H,H));
            if constexpr(measure){
                if(p==0)out.raw[a]+=dot(f[e],H);
                out.mean[a]+=.5*mean(r);
            }
            draw(f[e],H,r,beta*weight[a+1],rng[a]);
        }
        return out;
    }
    std::array<double,5> action(const Field& f)const{
        std::array<double,5> val{};
        for(const auto& p:faces){
            const auto& loop=p.loop;
            val[p.group]+=mul(mul(read(f,loop[0]),read(f,loop[1])),
                              mul(read(f,loop[2]),read(f,loop[3])))[0];
        }
        return val;
    }
    void check()const{
        Random rsa(55239981);Field ends(12*v);
        for(auto& q:ends)q=rsa.haar();
        Field f=initialize(rsa,true,ends),gauge=f;
        std::vector<Q> vertex(planes*v);
        for(auto& q:vertex)q=rsa.haar();
        for(unsigned e=0;e<f.size();++e)
            gauge[e]=mul(mul(vertex[vertices[e][0]],f[e]),inverse(vertex[vertices[e][1]]));
        auto old=action(f),gauged=action(gauge);
        double err=0;
        for(int j=0;j<5;++j)err=std::max(err,std::abs(old[j]-gauged[j]));
        for(unsigned e=0;e<f.size();++e){
            Q before=f[e],replacement=rsa.haar(),H=staple<true>(f,e);
            if(e%5!=0)continue;
            f[e]=replacement;auto updated=action(f);f[e]=before;
            double delta=0;
            for(int j=0;j<5;++j)delta+=weight[j]*(updated[j]-old[j]);
            err=std::max(err,std::abs(delta-dot(replacement,H)+dot(before,H)));
        }
        for(int a=0;a<4;++a)for(const auto& half:side[a]){
            double score=0;
            for(int e:half){
                if(graph[e].count!=6)throw std::logic_error("boundary incidence");
                score+=dot(f[e],staple<false>(f,e));
            }
            err=std::max(err,std::abs(old[a+1]-score));
        }
        // The discrete central mixed derivative of this affine energy vanishes.
        // Independent vertex frames, including all four exterior slices, were changed above.
        if(err>1e-10)throw std::logic_error("gauge, weighted staple or checkerboard mismatch");
        std::cout<<"h "<<h<<" faces "<<faces.size()<<" gauge, staple and two-color errors "<<err<<'\n';
    }
};

Field read_root(const char* path){
    Field end(4*3*12*12*12);
    std::ifstream in(path,std::ios::binary);
    if(!in.read(reinterpret_cast<char*>(end.data()),std::streamsize(end.size()*sizeof(Q))))throw std::runtime_error("short root");
    if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("long root");
    for(const auto& q:end)if(std::abs(dot(q,q)-1)>1e-10)throw std::runtime_error("incorrect root quaternion");
    return end;
}
std::array<double,2> score(const std::array<double,4>& s){return {beta*(s[1]-s[0]),beta*(s[3]-s[2])};}
void run(int root,int clone,const char* filename,bool short_check,int h=3,bool deep=false){
    if(root<0||root>=12||clone<0||clone>=4)throw std::invalid_argument("root or clone");
    if(h!=3&&h!=5)throw std::invalid_argument("thickness 3 or 5");
    Bridge b(12,h);
    SpinMean spin(beta/2);
    std::uint64_t base=4711003371017ULL+419385070311ULL+802981ULL*root+4719211ULL*clone;
    if(deep)base+=393015102891ULL+28166638137ULL*h;
    Random bulk(base),start(base+73153288891ULL);
    std::array<Random,4> arm{Random(base+600794731ULL),Random(base+1201589462ULL),
                             Random(base+1802384193ULL),Random(base+2403178924ULL)};
    auto f=b.initialize(start,clone%2,read_root(filename));
    int warm=short_check?1:(clone<2?256:448),records=short_check?4:(deep?256:768);
    auto update=[&](){b.bulk_update(f,bulk);b.seam_update<false>(f,arm,spin);};
    for(int j=0;j<warm;++j)update();
    std::cout<<std::setprecision(17)<<(deep?"id,rb6L,rb6R,rb12L,rb12R,rb24L,rb24R,rb48L,rb48R\n":
                                             "id,rawL,rawR,rb1L,rb1R,rb3L,rb3R,rb6L,rb6R\n");
    for(int k=0;k<records;++k){
        update();update();
        std::array<double,2> acc{},raw{},one{},three{};
        std::array<std::array<double,2>,4> checkpoints{};
        for(int j=0;j<(deep?48:6);++j){
            Seams s=b.seam_update<true>(f,arm,spin);
            auto v=score(s.mean);
            for(int i=0;i<2;++i)acc[i]+=v[i];
            if(j==0){raw=score(s.raw);one=v;}
            if(j==2){three={acc[0]/3,acc[1]/3};}
            if(deep&&(j==5||j==11||j==23||j==47)){
                int bin=j==5?0:j==11?1:j==23?2:3;
                checkpoints[bin]={acc[0]/(j+1),acc[1]/(j+1)};
            }
        }
        std::cout<<k;
        if(deep){
            for(const auto& value:checkpoints)std::cout<<','<<value[0]<<','<<value[1];
        }else{
            std::cout<<','<<raw[0]<<','<<raw[1]<<','<<one[0]<<','<<one[1]
                     <<','<<three[0]<<','<<three[1]<<','<<acc[0]/6<<','<<acc[1]/6;
        }
        std::cout<<'\n';
    }
}
}
#ifndef YM_INTERNAL_RESPONSE_NO_MAIN
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){
        response::Bridge(4,2,0.,1.).check();response::Bridge(4,3,.31,.74).check();
        response::SpinMean eval(response::beta/2);
        double error=0;
        for(int i=1;i<5001;++i){
            double r=(i-.236)*6/5001,k=r*response::beta/2;
            error=std::max(error,std::abs(eval(r)-r*std::cyl_bessel_i(2,k)/std::cyl_bessel_i(1,k)));
        }
        if(error>2e-12)throw std::logic_error("Bessel interpolation");
        std::cout<<"Bessel interpolation error "<<error<<'\n';
    }else if(argc==6&&std::string(argv[1])=="deep")
        response::run(std::stoi(argv[2]),std::stoi(argv[3]),argv[4],false,std::stoi(argv[5]),true);
    else if(argc==5&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"))
        response::run(std::stoi(argv[2]),std::stoi(argv[3]),argv[4],std::string(argv[1])=="bench");
    else throw std::invalid_argument("check or run/bench root clone file");
}
#endif
