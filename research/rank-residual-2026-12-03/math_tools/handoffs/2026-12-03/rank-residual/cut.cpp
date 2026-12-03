// Compiled below the public paired-path helpers. Two genuine open N-step cylinders.
namespace cut {
using paired::V;
using paired::beta;
using paired::read_block;
using paired::logz;
constexpr int N=6;
struct Open {
    Slab slab;
    std::vector<Q> state,target;
    std::vector<int> even,other;
    Open(Random& init):slab(6,N,0.,init,false,false),state(4*N*V),target(3*V){
        read_block(state);read_block(target);
        for(int i:slab.dynamic){
            int t=i/(4*V),x=(i/4)%V;
            if(t==N-1 && i%4==0 && ((x+x/6+x/36)&1)==0)even.push_back(i);
            else other.push_back(i);
        }
        if(even.size()!=V/2 || other.size()+even.size()!=V*(4*N-3))
            throw std::runtime_error("unexpected open support");
    }
    void reset(){
        for(unsigned i=0;i<state.size();++i)slab.links[i].value=state[i];
    }
    void set(double s){
        for(int j=0;j<V;j++)for(int d=1;d<=3;d++){
            int i=j*4+d;auto& v=slab.links[4*N*V+i].value;
            for(int t=0;t<4;t++)v[t]=(1-s)*state[i][t]+s*target[3*j+d-1][t];
        }
    }
    double score(double s){
        set(s);double out=0.;
        for(int i:even){
            auto a=slab.staple(i);out+=logz(dot(a,a));
        }
        return out;
    }
    void update(int i,Random& random,bool reflect){
        Q a=slab.staple(i);auto& q=slab.links[i].value;
        double norm=std::sqrt(dot(a,a));
        if(!norm){if(!reflect)q=random.haar();return;}
        for(double& v:a)v/=norm;
        if(reflect){
            double k=2*dot(a,q);
            for(int j=0;j<4;j++)q[j]=k*a[j]-q[j];
        }else q=mul(a,random.central(beta*norm));
    }
    void scan(Random& gen){
        for(int i:even)update(i,gen,false);
        if(gen.uniform()<.5){
            for(int i:other)update(i,gen,false);
            for(auto i=other.rbegin();i!=other.rend();++i)update(*i,gen,true);
        }else{
            for(int i:other)update(i,gen,true);
            for(auto i=other.rbegin();i!=other.rend();++i)update(*i,gen,false);
        }
    }
};
int run(int i,int depth){
    Random init(191);
    Open a(init),b(init);
    a.reset();b.reset();
    std::cout<<std::setprecision(17);
    for(int j=0;j<=4;j++)std::cout<<a.score(j*.25)<<","<<b.score(j*.25)<<",";
    for(int k=0;k<2;k++){
        Random gen(6814277391141ULL+135913ULL*i+949711ULL*k);
        a.reset();b.reset();
        double wa=0,wb=0,sq=0;
        for(int j=0;j<depth;j++){
            double t=j/double(depth),u=(j+1)/double(depth);
            double xa=a.score(t),xb=b.score(t);
            double ya=a.score(u),yb=b.score(u);
            wa+=xa-ya;wb+=xb-yb;
            double delta=(xa-ya)+(xb-yb);sq+=delta*delta;
            if(j+1<depth){a.scan(gen);b.scan(gen);}
        }
        std::cout<<wa<<","<<wb<<","<<sq<<(k==0?",":"\n");
    }
    return 0;
}
}
int main(int argc,char** argv){
    if(argc!=3)return 3;
    return cut::run(std::stoi(argv[1]),std::stoi(argv[2]));
}
