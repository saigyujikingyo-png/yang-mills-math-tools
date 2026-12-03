// Continuation of the archived seam-motion program, sharing its exact arm coordinates.
namespace fork_motion {
struct Trial : Arm {
    using Arm::Arm;
    void sweep(bool forward,Random* rng){
        for(int k=0,N=box.dynamic.size();k<N;++k){
            int i=box.dynamic[forward?k:N-1-k];
            Q& q=box.links[i].value;
            Q u=box.staple(i);
            double uu=dot(u,u);
            if(rng){
                if(uu==0.)q=rng->haar();
                else {
                    const double len=std::sqrt(uu);
                    for(double& t:u)t/=len;
                    q=mul(u,rng->central(coupling*len));
                }
            } else if(uu!=0.){
                double a=2.*dot(q,u)/uu;
                for(int i=0;i<4;++i)q[i]=a*u[i]-q[i];
                q=normalized(q);
            }
        }
    }
    // The source is always oriented from canonical node j to j+block.
    // Pull the seven intermediate, deterministic reflections into this ratio.
    double jump(int j,int block,int n,bool audit){
        auto old=box.snapshot();
        double prec=audit?active():0.,w=0.;
        for(int l=1;l<=block;++l){
            w+=score()/n;
            set(double(j+l)/n);
            if(l<block)sweep(true,nullptr);
        }
        if(audit){
            compare(active()-prec,w);
            double back=0.;
            for(int l=block;l>0;--l){
                back-=score()/n;
                set(double(j+l-1)/n);
                if(l>1)sweep(false,nullptr);
            }
            compare(back,-w);
            for(int k:box.dynamic) for(int j=0;j<4;++j)compare(old[k][j],box.links[k].value[j]);
        }
        for(size_t k=0;k<old.size();++k)box.links[k].value=old[k];
        return w;
    }
    // Observation stream has its own seed and is never fed back to the proposed move.
    void observe(int j,int block,int n,int count,std::uint64_t seed,double prefix,bool audit){
        Random r(seed);
        auto old=box.snapshot();
        std::cout<<','<<j<<','<<prefix;
        for(int l=0;l<=count;++l){
            if(l){
                sweep(false,&r); // K* first, then K. Samples (K* K)^l g.
                sweep(true,&r);
            }
            std::cout<<','<<jump(j,block,n,audit&&l==0);
        }
        for(size_t k=0;k<old.size();++k)box.links[k].value=old[k];
    }
};
void trajectory(const std::string& path,int pair,int draw,int fork,int replica,int dir,
                std::uint64_t base,int n,int block,int count,const std::vector<int>& nodes){
    int offset=pair*2+(draw==48);
    Random coin(33129947ULL+offset);
    int sign=coin.uniform()<.5?1:-1;
    auto a=read_field(path,2*pair,draw),b=read_field(path,2*pair+1,draw);
    const auto& y=sign>0?a[3]:b[3];const auto& v=sign>0?b[3]:a[3];
    auto h=relative(y.frame,v.frame);
    Graph(y.spatial,v.spatial).ascend(h,64);
    if(fallbacks)throw std::runtime_error("unexpected fallback");
    if(replica)for(auto& x:h)x=inverse(x);
    std::uint64_t seed=base+10000*offset+100*fork+10*replica+(dir<0);
    Random rng(seed);
    Trial arm(replica?b:a,replica?a:b,dir,sign,h,rng);
    std::cout<<pair<<','<<draw<<','<<sign<<','<<fork<<','<<replica<<','<<dir<<','<<seed<<','<<arm.trial-arm.original;
    double w=0;
    for(int j=1;j<=n;++j){
        int node=sign>0?j:n-j;
        w+=sign*arm.score()/n;
        arm.set(double(node)/n);
        if(j==n)break;
        auto it=std::find(nodes.begin(),nodes.end(),node);
        if(it!=nodes.end()){
            if(node%block || node+block>n)throw std::runtime_error("incorrect subgrid");
            arm.observe(node,block,n,count,seed+1000000ULL*(1+(it-nodes.begin())),w,fork==0);
        }
        arm.sweep(sign>0,node%block?nullptr:&rng);
    }
    std::cout<<','<<w<<','<<arm.maxerr<<'\n';
}
}
int main(int argc,char** argv){
    if(argc<12)return 2;
    std::cout<<std::setprecision(17);
    std::vector<int> nodes;
    for(int i=11;i<argc;++i)nodes.push_back(std::stoi(argv[i]));
    fork_motion::trajectory(argv[1],std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),
        std::stoi(argv[5]),std::stoi(argv[6]),std::stoull(argv[7]),std::stoi(argv[8]),
        std::stoi(argv[9]),std::stoi(argv[10]),nodes);
}
