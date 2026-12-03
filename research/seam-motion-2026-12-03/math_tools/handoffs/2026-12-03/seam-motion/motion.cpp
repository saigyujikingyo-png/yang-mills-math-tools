// Appended to the frozen geometry by replay.py. Fields are never modified on disk.
#include <cassert>
namespace fork_motion {
using namespace seam_alignment;
constexpr int V=number;
int at(int t,int x,int d){return 4*(t*V+x)+d;}
Q link(const Snapshot& a,int dir,int t,int x){
    return dir==1?a[t].time[x]:inverse(a[5-t].time[x]);
}
Q trans(const Q& a,const Q& y,const Q& b){return mul(mul(a,y),inverse(b));}

struct Arm {
    Slab box;
    Space start,delta;
    int sign;
    double original=0,trial=0,raw=0,maxerr=0;
    Arm(const Snapshot& a,const Snapshot& other,int dir,int sign_,const Spins& h, Random& r)
    :box(side,3,0.,r,false),start(V),delta(V),sign(sign_){
        assert(box.dynamic.size()==9*V);
        for(int t=0;t<3;++t) for(int x=0;x<V;++x){
            Q g=link(a,dir,t,x);
            if(sign<0 && t==2)g=mul(g,inverse(h[x]));
            box.links[at(t,x,0)].value=g;
            for(int d=0;d<3;++d)
                box.links[at(t,x,d+1)].value=a[(6+dir*t)%6].spatial[x][d];
        }
        for(int x=0;x<V;++x)for(int d=0;d<3;++d){
            int y=sites[x].next[d];
            auto u=a[3].spatial[x][d],v=other[3].spatial[x][d];
            Q left=sign>0?u:v, right=trans(h[x],sign>0?v:u,h[y]);
            start[x][d]=left;
            for(int i=0;i<4;++i)delta[x][d][i]=right[i]-left[i];
            Q l=link(a,dir,2,x),m=link(a,dir,2,y);
            Q p=box.links[at(2,x,d+1)].value;
            original+=coupling*dot(mul(l,u),mul(p,m));
            raw+=coupling*dot(mul(l,v),mul(p,m));
            Q l2=mul(l,sign>0?h[x]:inverse(h[x]));
            Q m2=mul(m,sign>0?h[y]:inverse(h[y]));
            trial+=coupling*dot(mul(l2,v),mul(p,m2));
        }
        set(sign<0?1.:0.);
        double ref=terminal();
        compare(original,ref);
        compare(score()*sign,trial-original);
        set(sign<0?0.:1.);
        compare(trial,terminal());
        set(sign<0?1.:0.);
    }
    void compare(double u,double v){
        maxerr=std::max(maxerr,std::abs(u-v));
        if(!std::isfinite(maxerr)||maxerr>2e-7)throw std::runtime_error("work or face mismatch");
    }
    void set(double s){
        for(int x=0;x<V;++x)for(int d=0;d<3;++d){
            auto& q=box.links[at(3,x,d+1)].value;
            for(int i=0;i<4;++i)q[i]=start[x][d][i]+s*delta[x][d][i];
        }
    }
    double score()const{
        double z=0.;
        for(int x=0;x<V;++x)for(int d=0;d<3;++d){
            int y=sites[x].next[d];
            z+=dot(mul(box.links[at(2,x,0)].value,delta[x][d]),
                   mul(box.links[at(2,x,d+1)].value,box.links[at(2,y,0)].value));
        }
        return coupling*z;
    }
    double terminal()const{
        double z=0;
        for(auto& f:box.faces)if(f.t==2&&f.mu==0)z+=1-box.deficit(f.loop);
        return coupling*z;
    }
    double active()const{
        double z=0;
        for(auto& f:box.faces)if(f.mu==0 || (f.t>0&&f.t<3))z+=1-box.deficit(f.loop);
        return coupling*z;
    }
    // Independent action calculation for the first branch at every short node:
    // log target at the end minus log source at the start, plus adjoint log ratios.
    double run(int n,Random& rng,bool audit,bool mix){
        double w=0, telescoping=audit?-active():0.;
        for(int j=1;j<=n;++j){
            w+=sign*score()/n;
            set(sign>0?double(j)/n:double(n-j)/n);
            if(j==n)break;
            double before=audit?active():0.;
            double local=0.;
            for(int k=0,N=box.dynamic.size();k<N;++k){
                int i=box.dynamic[sign>0?k:N-1-k];
                auto& q=box.links[i].value;
                Q u=box.staple(i);
                double length=mag(u);
                if(audit)local+=dot(u,q);
                int node=sign>0?j:n-j;
                if(mix && node%4!=0) {
                    if(length>0) {
                        double c=2*dot(q,u)/dot(u,u);
                        for(int a=0;a<4;++a) q[a]=c*u[a]-q[a];
                        q=normalized(q);
                    }
                } else q=length>0 ? mul(normalized(u),rng.central(coupling*length)) : rng.haar();
                if(audit)local-=dot(u,q);
            }
            if(audit){
                compare(coupling*local,before-active());
                telescoping+=coupling*local;
            }
        }
        if(audit) compare(telescoping+active(),w);
        return w;
    }
};

void output(const std::string& folder,int pair,int draw,int n){
    bool mix=n<0;
    if(mix)n=-n;
    const int offset=pair*2+(draw==48);
    Random coin(33129947ULL+offset);
    int sign=coin.uniform()<.5?1:-1;
    auto a=read_field(folder,2*pair,draw),b=read_field(folder,2*pair+1,draw);
    const auto& y=sign>0?a[3]:b[3];
    const auto& v=sign>0?b[3]:a[3];
    auto h=relative(y.frame,v.frame);
    Graph(y.spatial,v.spatial).ascend(h,64);
    if(fallbacks)throw std::runtime_error("unexpected gauge fallback");
    for(int fork=0;fork<(n==1?1:4);++fork){
        for(int replica=0;replica<2;++replica){
            Spins hh=h;
            if(replica)for(auto& t:hh)t=inverse(t);
            for(int dir:{1,-1}){
                const std::uint64_t seed=101022614159ULL+1000000ULL*n+10000*offset+100*fork+10*replica+(dir<0)+mix*9000000000ULL;
                Random rng(seed);
                Arm arm(replica?b:a,replica?a:b,dir,sign,hh,rng);
                double w=arm.run(n,rng,n<=8&&fork==0,mix);
                std::cout<<pair<<','<<draw<<','<<sign<<','<<(mix?-n:n)<<','<<fork<<','<<replica<<','<<dir<<','
                    <<seed<<','<<arm.raw-arm.original<<','<<arm.trial-arm.original<<','<<w<<','<<arm.maxerr<<'\n';
            }
        }
    }
}
}
int main(int argc,char** argv){
    if(argc!=5)return 2;
    std::cout<<std::setprecision(17);
    fork_motion::output(argv[1],std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]));
}
