// Read the existing 12^3 x 6 Wilson snapshots. Store conditional slab scores and their tree-flow derivative.
#define main kernel_bridge_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main
#include <fstream>

namespace kernel_bridge {
constexpr int L=12,T=6,V=L*L*L;
constexpr double beta=2.299188;
using Field=std::vector<Q>;
int id(int t,int x,int mu){return 4*(t*V+x)+mu;}
int next(int x,int mu){int d=mu==1?1:mu==2?L:L*L;return x+d*((x/d)%L==L-1?1-L:1);}
Q sum(const Q& a,const Q& b){Q c=a;for(int i=0;i<4;++i)c[i]+=b[i];return c;}

Field tangents(const Field& original){
    Field gradients(original.size());
    for(int t=0;t<T;++t){
        std::vector<Q> frame(V,identity);std::vector<bool> tree(4*V);
        for(int x=1;x<V;++x){
            int mu=x%L?1:(x/L)%L?2:3;
            int parent=x-(mu==1?1:mu==2?L:L*L);
            tree[4*parent+mu]=true;
            frame[x]=mul(frame[parent],original[id(t,parent,mu)]);
        }
        for(int x=0;x<V;++x)for(int mu=1;mu<=3;++mu)if(!tree[4*x+mu]){
            int y=next(x,mu),e=id(t,x,mu);
            Q g=mul(mul(frame[x],original[e]),inverse(frame[y]));
            Q dg{(1-g[0]*g[0])/2,-g[0]*g[1]/2,-g[0]*g[2]/2,-g[0]*g[3]/2};
            gradients[e]=mul(mul(inverse(frame[x]),dg),frame[y]);
        }
    }
    return gradients;
}

std::array<double,2> score(const Field& u,const Field& v,int left,int width){
    double a=0,b=0;
    for(int k=0;k<width;++k){
        int t=(left+k)%T,top=(t+1)%T;
        for(int x=0;x<V;++x)for(int mu=1;mu<=3;++mu){
            int y=next(x,mu);
            int e=id(t,x,0),et=id(top,x,mu),eb=id(t,x,mu),er=id(t,y,0);
            Q up=mul(u[e],u[et]),down=mul(u[eb],u[er]);
            a+=dot(up,down);
            if(k==0)b+=dot(up,mul(v[eb],u[er]));
            if(k==width-1)b+=dot(mul(u[e],v[et]),down);
            if(k>0)for(int nu=mu+1;nu<=3;++nu){
                Q first=mul(u[eb],u[id(t,y,nu)]);
                Q second=mul(u[id(t,x,nu)],u[id(t,next(x,nu),mu)]);
                a+=dot(first,second);
            }
        }
    }
    return {a,b};
}

Field read(const std::string& path){
    std::ifstream in(path,std::ios::binary);if(!in)throw std::invalid_argument("snapshot missing");
    Field u(4*T*V);
    for(Q& q:u){
        for(double& c:q){float x;in.read(reinterpret_cast<char*>(&x),sizeof(x));c=x;}
        if(!in||!(std::abs(dot(q,q)-1)<2e-6))throw std::runtime_error("invalid snapshot");
        q=normalized(q);
    }
    if(in.peek()!=EOF)throw std::runtime_error("snapshot geometry");
    return u;
}

void check(const Field& u,const Field& v){
    constexpr double eps=1e-5;
    for(int width:{1,2}){
        Field plus=u,minus=u,zero(u.size());
        for(int t:{0,width})for(int x=0;x<V;++x)for(int mu=1;mu<=3;++mu){
            int e=id(t,x,mu);
            Q d=v[e];for(double& c:d)c*=eps;
            plus[e]=normalized(sum(u[e],d));for(double& c:d)c=-c;
            minus[e]=normalized(sum(u[e],d));
        }
        double expected=(score(plus,zero,0,width)[0]-score(minus,zero,0,width)[0])/(2*eps);
        if(std::abs(expected-score(u,v,0,width)[1])>2e-5)
            throw std::runtime_error("slab endpoint score finite-difference check");
    }
}

void sample(const std::string& path,unsigned long long seed,int burn,int count,int stride){
    if(burn<0||count<4*stride||stride<1||count%(4*stride))throw std::invalid_argument("inner length");
    Field input=read(path),v=tangents(input);
    check(input,v);Random rng(seed);
    std::cout<<std::setprecision(14)<<"# start width parity block left inner_action flow_score\n";
    for(int start=0;start<3;++start)for(int mode=0;mode<3;++mode){
        int width=mode==0?1:2,parity=mode==2?1:0;
        Field u=input;
        for(int e=0;e<int(u.size());++e){
            bool frozen=e%4!=0&&(e/(4*V))%width==parity;
            if(!frozen&&start)u[e]=start==1?rng.haar():identity;
        }
        Slab box(L,T,0,rng,false,true);box.restore_snapshot(u);
        std::array<std::array<double,2>,T> sums{};
        for(int sweep=1;sweep<=burn+count;++sweep){
            box.sweep(beta,rng,parity,width);
            if(sweep<=burn||(sweep-burn)%stride)continue;
            u=box.snapshot();
            for(int t=parity;t<T;t+=width){
                auto values=score(u,v,t,width);for(int j=0;j<2;++j)sums[t][j]+=values[j];
            }
            if((sweep-burn)%(count/4)==0){
                for(int t=parity;t<T;t+=width){
                    std::cout<<start<<" "<<width<<" "<<parity<<" "<<(sweep-burn)/(count/4)-1<<" "<<t;
                    for(double d:sums[t])std::cout<<" "<<d*(4.*stride/count);
                    std::cout<<"\n";
                }
                sums={};
            }
        }
    }
}
}
int main(int argc,char** argv){
    if(argc!=6)return 2;
    kernel_bridge::sample(argv[1],std::stoull(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5]));
}
