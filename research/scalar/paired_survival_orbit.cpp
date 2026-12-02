// Fixed-endpoint, Metropolis-corrected translation changes on ordinary Wilson roots.
#define YM_MIXED_SLICE_LIBRARY
#include "mixed_slice_measure.cpp"
#include <chrono>

namespace orbit {
using slice::Fields;
using slice::put;
using Spatial = std::vector<Q>;
using Path = std::array<int, 3>;

int parity(int label) { return __builtin_popcount(unsigned(label)) % 2; }
int xshift(int label) { return (label & 1) + ((label >> 1) & 1); }
int yshift(int label) { return label >> 2; }

struct Orientation {
    int sx=1,sy=1;
    bool swap=false;
    std::array<int,2> shift(int x,int y) const { return swap?std::array<int,2>{sx*y,sy*x}:std::array<int,2>{sx*x,sy*y}; }
};

// Return the canonical twisted field in the original source axes before any
// tree gauge or sweep. The physical kernel on each arm then has the same
// ordering in every total-seam stratum, independently of the opposite label.
Fields source_axes(const Fields& input,int l,int n,Orientation rotation){
    int v=l*l*l;Fields out(input.size());
    auto site=[&](int x,int y,int z){auto u=rotation.shift(x,y);return slice::mod(u[0],l)+l*slice::mod(u[1],l)+l*l*z;};
    auto edge=[&](int t,int w,int mu){return 2*(4*(t*v+w)+mu);};
    for(int t=0;t<n;++t)for(int x=0;x<l;++x)for(int y=0;y<l;++y)for(int z=0;z<l;++z){
        int canonical=site(x,y,z),lab=x+l*y+l*l*z;
        for(int mu:{0,3})put(out,edge(t,lab,mu),input[edge(t,canonical,mu)]);
        for(int i=0;i<2;++i){
            auto d=rotation.shift(i==0,i==1);int axis=d[0]?1:2,sign=d[0]+d[1];
            int start=sign>0?canonical:site(x+(i==0),y+(i==1),z);
            put(out,edge(t,lab,i+1),input[edge(t,start,axis)^(sign<0)]);
        }
    }
    return out;
}

struct FixedPin {
    Spatial links;
    Spatial gauges;
};

class Arm {
    int side, width, volume, step;
    double beta;
    std::vector<std::vector<Path>> incidence;
    std::vector<std::array<int,4>> plaquettes;
    std::vector<int> dynamic;
    std::vector<std::array<int,3>> neighbor;
    int link(int t,int v,int mu) const { return 2*(4*(t*volume+v)+mu); }
    void add_face(std::array<int,4> face) {
        plaquettes.push_back(face);
        for(int j=0;j<4;++j){
            int e=face[j],a=face[(j+1)%4],b=face[(j+2)%4],c=face[(j+3)%4];
            incidence[e/2].push_back((e&1)?Path{a,b,c}:Path{c^1,b^1,a^1});
        }
    }
    int translate(int v,int a,int b) const {
        return slice::mod(v%side+step*a,side)
              +side*slice::mod(v/side%side+step*b,side)+side*side*(v/(side*side));
    }
public:
    Arm(int l,int b,double coupling):side(l),width(b),volume(l*l*l),step(l/3),
        beta(coupling),incidence(4*(b+1)*volume),neighbor(volume){
        for(int v=0;v<volume;++v)for(int i=0;i<3;++i){
            int s=i==0?1:(i==1?l:l*l);
            neighbor[v][i]=v+s*((v/s)%l==l-1?1-l:1);
        }
        for(int t=0;t<=width;++t)for(int v=0;v<volume;++v){
            for(int i=0;i<3;++i){
                int w=neighbor[v][i];
                if(t<width)add_face({link(t,v,0),link(t+1,v,i+1),link(t,w,0)^1,link(t,v,i+1)^1});
                if(t>0&&t<width)for(int j=i+1;j<3;++j)
                    add_face({link(t,v,i+1),link(t,w,j+1),link(t,neighbor[v][j],i+1)^1,link(t,v,j+1)^1});
            }
            for(int mu=0;mu<4;++mu)
                if((t<width&&mu==0)||(t>0&&t<width&&mu))dynamic.push_back(link(t,v,mu)/2);
        }
        for(int e:dynamic)if(incidence[e].size()!=6)throw std::logic_error("open arm incidence");
    }
    Fields extract(const Fields& circle,int period,int origin,int direction,int twist_x=0,int twist_y=0) const {
        Fields out(2*incidence.size(),identity);
        for(int t=0;t<=width;++t)for(int v=0;v<volume;++v){
            int absolute=origin+direction*t,time=slice::mod(absolute,period);
            auto place=[&](int u){
                int turns=(u-slice::mod(u,period))/period+(direction<0);
                return translate(v,turns*twist_x,turns*twist_y);
            };
            for(int i=1;i<4;++i)put(out,link(t,v,i),circle[link(time,place(absolute),i)]);
            if(t<width){
                int u=absolute-(direction<0),bond=slice::mod(u,period);
                put(out,link(t,v,0),circle[link(bond,place(u),0)^(direction<0)]);
            }
        }
        return out;
    }
    FixedPin pin(const Fields& original,int old,int label,Orientation orientation={}) const {
        FixedPin result{Spatial(3*volume),Spatial(volume,identity)};
        auto d=orientation.shift(xshift(label)-xshift(old),yshift(label)-yshift(old));
        auto raw=[&](int v,int mu)->const Q& {
            return original[link(0,translate(v,d[0],d[1]),mu+1)];
        };
        for(int v=1;v<volume;++v){
            int mu=v%side?0:(v/side%side?1:2),s=mu==0?1:(mu==1?side:side*side);
            result.gauges[v]=mul(result.gauges[v-s],raw(v-s,mu));
        }
        for(int v=0;v<volume;++v)for(int i=0;i<3;++i)
            result.links[3*v+i]=mul(mul(result.gauges[v],raw(v,i)),inverse(result.gauges[neighbor[v][i]]));
        return result;
    }
    void rotate_temporals(Fields& state,const FixedPin& pin) const {
        for(int v=0;v<volume;++v){
            int e=link(0,v,0);put(state,e,mul(pin.gauges[v],state[e]));
        }
    }
    void install_pin(Fields& f,const Spatial& p) const {
        for(int v=0;v<volume;++v)for(int i=0;i<3;++i)put(f,link(0,v,i+1),p[3*v+i]);
    }
    Q staple(const Fields& f,int e) const {
        Q h{};
        for(const auto& p:incidence[e]){
            Q q=mul(mul(f[p[0]],f[p[1]]),f[p[2]]);
            for(int j=0;j<4;++j)h[j]+=q[j];
        }
        return h;
    }
    void sweep(Fields& f,bool reverse,Random& rng) const {
        for(size_t j=0;j<dynamic.size();++j){
            int e=dynamic[reverse?dynamic.size()-1-j:j];
            Q h=staple(f,e);double n=std::sqrt(dot(h,h));
            if(n==0.)put(f,2*e,rng.haar());
            else {for(double& v:h)v/=n;put(f,2*e,mul(h,rng.central(beta*n)));}
        }
    }
    double action(const Fields& f) const {
        double total=0;
        for(auto p:plaquettes)total+=dot(mul(f[p[0]],f[p[1]]),mul(f[p[3]^1],f[p[2]^1]));
        return total;
    }
    double score(const Fields& f,const Spatial& difference) const {
        double total=0;
        for(int v=0;v<volume;++v)for(int i=0;i<3;++i){
            Q transported=mul(mul(f[link(0,v,0)],f[link(1,v,i+1)]),f[link(0,neighbor[v][i],0)^1]);
            total+=dot(transported,difference[3*v+i]);
        }
        return beta*total;
    }
    double switch_log(Fields f,const Spatial& from,const Spatial& to,int stages,Random& rng) const {
        Spatial delta(from.size()),pin(from);
        for(size_t i=0;i<from.size();++i)for(int j=0;j<4;++j)delta[i][j]=to[i][j]-from[i][j];
        double work=0;
        for(int k=0;k<stages;++k){
            if(k){
                double s=double(k)/stages;
                for(size_t i=0;i<from.size();++i)for(int j=0;j<4;++j)pin[i][j]=from[i][j]+s*delta[i][j];
                install_pin(f,pin);
                sweep(f,rng.uniform()<.5,rng);
            }
            work+=score(f,delta)/stages;
        }
        return work;
    }
    std::array<double,3> observe(const Fields& raw,int old,int stages,Random& rng,Orientation rotation={}) const {
        const auto base=pin(raw,old,old);
        Fields start=raw;
        rotate_temporals(start,base);
        install_pin(start,base.links);
        std::array<double,2> acceptance{};
        for(double& a:acceptance){
            int proposal;
            do{proposal=int(8*rng.uniform());}while(parity(old)==parity(proposal));
            const auto target=pin(raw,old,proposal,rotation);
            a=std::exp(std::min(0.,switch_log(start,base.links,target.links,stages,rng)));
        }
        double a=acceptance[0],b=acceptance[1];
        return {a,b,(a+b-a*b)/2};
    }
    double check(Random& rng,int l,int b){
        slice::Box circle(l,4*l,l/3,0);
        auto raw=extract(circle.initial(rng,true),4*l,1,-1),fixed=raw;
        auto p=pin(raw,3,3),q=pin(raw,3,5);
        rotate_temporals(fixed,p);install_pin(fixed,p.links);
        double err=std::abs(action(raw)-action(fixed));
        double original=action(fixed);
        Spatial delta=p.links;
        for(size_t i=0;i<delta.size();++i)for(int j=0;j<4;++j)delta[i][j]=q.links[i][j]-p.links[i][j];
        install_pin(fixed,q.links);
        err=std::max(err,std::abs(beta*(action(fixed)-original)-score(fixed,delta)));
        for(size_t i=0;i<delta.size();++i)for(int j=0;j<4;++j)delta[i][j]=p.links[i][j]+.36*delta[i][j];
        install_pin(fixed,delta);double initial=action(fixed);
        for(size_t j=0;j<dynamic.size();j+=13){
            int e=2*dynamic[j];auto old=fixed[e],u=rng.haar(),h=staple(fixed,e/2);
            put(fixed,e,u);err=std::max(err,std::abs(action(fixed)-initial-dot(h,u)+dot(h,old)));put(fixed,e,old);
        }
        auto last=fixed;
        sweep(fixed,false,rng);
        for(int v=0;v<volume;++v)for(int i=1;i<4;++i)
            for(int t:{0,b})if(last[link(t,v,i)]!=fixed[link(t,v,i)])throw std::logic_error("endpoint moved");
        return err;
    }
    double magnetic_boundary(const Fields& state,int time) const {
        double total=0;
        for(int v=0;v<volume;++v)for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
            total+=dot(mul(state[link(time,v,i+1)],state[link(time,neighbor[v][i],j+1)]),
                       mul(state[link(time,v,j+1)],state[link(time,neighbor[v][j],i+1)]));
        }
        return total;
    }
};

int observed_label(Random& rng){
    // Draw two independent source labels conditioned on the same total displacement.
    while(true){
        int a=int(8*rng.uniform()),b=int(8*rng.uniform());
        if(xshift(a)==xshift(b)&&yshift(a)==yshift(b))return a;
    }
}

struct LabelPair { int left,right; Orientation orientation; };
LabelPair select_labels(int stratum,Random& rng){
    if(!stratum){int h=observed_label(rng);return {h,h,{}};}
    while(true){
        int l=int(8*rng.uniform()),r=int(8*rng.uniform());
        Orientation rotation{rng.uniform()<.5?-1:1,rng.uniform()<.5?-1:1,rng.uniform()<.5};
        auto d=rotation.shift(xshift(r)-xshift(l),yshift(r)-yshift(l));
        if(slice::mod(d[0],3)==1&&slice::mod(d[1],3)==(stratum==2))return {l,r,rotation};
    }
}

void run(int side,int chain,int warm,int records,int stride,int stages,int stratum){
    if((side!=3&&side!=6)||chain<0||warm<0||records<1||stride<1||stages<1||stratum<0||stratum>2)
        throw std::invalid_argument("run settings");
    double beta=side==3?2.299188:2.510363;
    int n=4*side;
    std::uint64_t seed=934618131641ULL+1847549ULL*side+376127ULL*chain+148917121ULL*stratum;
    Random outer(seed),inner(seed+19173441),labels(seed+54417791);
    slice::Box circle(side,n,side/3,stratum);
    auto root=circle.initial(outer,chain%2);
    Arm early(side,side,beta),late(side,5*side/3,beta);
    for(int i=0;i<warm;++i)circle.sweep(root,beta,outer);
    std::cout<<std::setprecision(17)<<"# side "<<side<<" N "<<n<<" beta "<<beta<<" chain "<<chain<<" seed "<<seed
             <<" warm "<<warm<<" hot "<<chain%2<<" records "<<records<<" stride "<<stride<<" stages "<<stages;
    if(stratum)std::cout<<" stratum "<<stratum;
    std::cout<<"\nroot,origin,label,plaquette,early_left_a,early_left_b,early_left_loss,early_right_a,early_right_b,early_right_loss,"
             <<"late_left_a,late_left_b,late_left_loss,late_right_a,late_right_b,late_right_loss";
    if(stratum)std::cout<<",right_label,sx,sy,swap";
    std::cout<<'\n';
    for(int j=0;j<records;++j){
        for(int i=0;i<stride;++i)circle.sweep(root,beta,outer);
        int origin=int(n*labels.uniform());
        auto draw=select_labels(stratum,labels);
        Fields laboratory;
        if(stratum)laboratory=source_axes(root,side,n,draw.orientation);
        const Fields& physical=stratum?laboratory:root;
        int dx=xshift(draw.right)-xshift(draw.left),dy=yshift(draw.right)-yshift(draw.left);
        std::cout<<j<<','<<origin<<','<<draw.left<<','<<circle.action(root)/(6.*n*side*side*side);
        for(Arm* arm:{&early,&late})for(int dir:{1,-1}){
            auto data=arm->observe(arm->extract(physical,n,origin,dir,dx,dy),dir==1?draw.left:draw.right,stages,inner);
            for(double value:data)std::cout<<','<<value;
        }
        if(stratum)std::cout<<','<<draw.right<<','<<draw.orientation.sx<<','<<draw.orientation.sy<<','<<draw.orientation.swap;
        std::cout<<'\n';
    }
}
}

int main(int argc,char** argv){
    using namespace orbit;
    if(argc==2&&std::string(argv[1])=="check"){
        Random rng(172846131);double error=0;
        for(int l:{3,6})for(int b:{l,5*l/3})error=std::max(error,Arm(l,b,2.4).check(rng,l,b));
        for(int l:{3,6})for(int k=0;k<3;++k){
            int n=4*l;Arm half(l,n/2,2.4);slice::Box box(l,n,l/3,k);
            auto root=box.initial(rng,true);
            for(int o:{0,n/2-1,n-1}){
                auto labels=select_labels(k,rng);
                int dx=xshift(labels.right)-xshift(labels.left),dy=yshift(labels.right)-yshift(labels.left);
                auto lab=source_axes(root,l,n,labels.orientation);
                auto a=half.extract(lab,n,o,1,dx,dy),b=half.extract(lab,n,o,-1,dx,dy);
                double combined=half.action(a)+half.action(b)+half.magnetic_boundary(a,0)+half.magnetic_boundary(a,n/2);
                error=std::max(error,std::abs(combined-box.action(root)));
                for(int v=0;v<l*l*l;++v)for(int i=1;i<4;++i){
                    int e=2*(4*(n/2*l*l*l+v)+i);
                    if(a[e]!=b[e])throw std::logic_error("opposite-slice coordinates do not agree");
                }
            }
        }
        std::cout<<"tree-gauge Wilson action, interpolation, frozen endpoints and intermediate staples: "<<error<<"\n";
        return error>1e-9;
    }
    if((argc==8||argc==9)&&std::string(argv[1])=="run"){
        run(std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6]),std::stoi(argv[7]),argc==9?std::stoi(argv[8]):0);
        return 0;
    }
    throw std::invalid_argument("check | run L chain warm records stride stages [stratum]");
}
