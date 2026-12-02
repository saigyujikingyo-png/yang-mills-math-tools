// Two conditional halves of an ordinary m x (2m)^3 Wilson circle, m divisible by six.
#define main refined_reflection_slab_main
#include "../slabs/heatbath.cpp"
#undef main

namespace refined_reflection {
using Field=std::vector<Q>;
struct Reading {double a=0,b=0,second=0,cross=0,block_second=0,block_cross=0;};
class Geometry {
    int m,l,v,h;
    std::vector<std::array<int,4>> next;
    double plaquette(const Field& u,int s,int i,int j)const{
        return dot(mul(u[4*s+i],u[4*next[s][i]+j]),mul(u[4*s+j],u[4*next[s][j]+i]));
    }
public:
    explicit Geometry(int t):m(t),l(2*m),v(l*l*l),h(m/6),next(m*v){
        if(m<6||m%6)throw std::invalid_argument("circle must have six equal blocks");
        for(int s=0;s<m*v;++s)for(int j=0;j<4;++j){
            int d=j==0?v:j==1?1:j==2?l:l*l,size=j==0?m:l;
            next[s][j]=s+d*((s/d)%size==size-1?1-size:1);
        }
    }
    void add(const Field& u,int offset,std::array<std::vector<double>,2>& total)const{
        for(int side=0;side<2;++side)for(int k=0;k<=h;++k){
            int t=(offset+h+3*h*side+k)%m;double weight=(k==0||k==h)?.5:1.;
            for(int x=0;x<v;++x){
                int s=t*v+x;double electric=0,magnetic=0;
                for(int i=1;i<4;++i){
                    if(k<h)electric+=plaquette(u,s,0,i);
                    for(int j=i+1;j<4;++j)magnetic+=plaquette(u,s,i,j);
                }
                total[side][x]+=(electric+weight*magnetic)/(6*h);
            }
        }
        for(auto& side:total)for(double& q:side)q-=.60;
    }
    Reading measure(const std::array<std::vector<double>,2>& total,int steps)const{
        Reading d;int block=h; // The 2^3 block on the fine grid and 1^3 on the coarse grid.
        std::vector<double> ba(v/(block*block*block)),bb(ba.size());
        for(int x=0;x<v;++x){
            double a=total[0][x]/steps,b=total[1][x]/steps;
            d.a+=a/v;d.b+=b/v;d.second+=(a*a+b*b)/(2*v);d.cross+=a*b/v;
            int dim=l/block;
            int box=(x%l)/block+dim*(((x/l)%l)/block+dim*((x/(l*l))/block));
            ba[box]+=a/(block*block*block);bb[box]+=b/(block*block*block);
        }
        for(size_t i=0;i<ba.size();++i){
            d.block_second+=(ba[i]*ba[i]+bb[i]*bb[i])/(2*ba.size());
            d.block_cross+=ba[i]*bb[i]/ba.size();
        }
        return d;
    }
    void check(){
        Random rng(631129);Slab box(l,m,0,rng,true,true);auto u=box.snapshot();
        double average=0;
        for(int offset=0;offset<3*h;++offset){
            std::array<std::vector<double>,2> sides{std::vector<double>(v),std::vector<double>(v)};
            add(u,offset,sides);auto d=measure(sides,1);average+=(d.a+d.b)/(6*h);
        }
        if(std::abs(.60+average-(1-box.action()/(6*m*v)))>2e-12)throw std::runtime_error("cell normalization");
        std::cout<<"all shifted half-cell sums equal the full six-orientation action\n";
    }
    void sample(int chain,int warm,int count,int depth,double beta,bool confirmation=false){
        unsigned long long change=confirmation?205111297ULL:0;
        Random outer(7825119840791ULL+313633*chain+change),inner(3009875320709ULL+245963*chain+change),
               origins(14390288819ULL+103079*chain);
        Slab box(l,m,0,outer,chain%2,true);
        for(int i=0;i<warm;++i)box.sweep(beta,outer);
        std::cout<<std::setprecision(15)<<"# chain draw depth offset m1 m2 point_second point_cross block_second block_cross wall_second wall_cross\n";
        for(int d=0;d<count;++d){
            for(int k=0;k<(confirmation?8:4);++k)box.sweep(beta,outer);
            int offset=confirmation?int(origins.uniform()*(3*h)):(chain+d)%(3*h);
            std::array<std::vector<double>,2> sums{std::vector<double>(v),std::vector<double>(v)};
            for(int k=1;k<=depth;++k){
                if(k>1)box.sweep(beta,inner,offset,3*h);
                add(box.snapshot(),offset,sums);
                if((k&(k-1))&&k!=depth)continue;
                auto p=measure(sums,k);
                std::cout<<chain<<" "<<d<<" "<<k<<" "<<offset<<" "<<p.a<<" "<<p.b<<" "<<p.second
                         <<" "<<p.cross<<" "<<p.block_second<<" "<<p.block_cross<<" "<<(p.a*p.a+p.b*p.b)/2
                         <<" "<<p.a*p.b<<"\n";
            }
        }
    }
};
}
int main(int argc,char** argv){
    if(argc==3&&std::string(argv[1])=="check"){refined_reflection::Geometry(std::stoi(argv[2])).check();return 0;}
    if(argc!=7&&argc!=8)return 2;
    bool confirm=argc==8&&std::string(argv[7])=="confirm";
    if(argc==8&&!confirm)return 2;
    refined_reflection::Geometry g(std::stoi(argv[1]));
    g.sample(std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5]),std::stod(argv[6]),confirm);
}
