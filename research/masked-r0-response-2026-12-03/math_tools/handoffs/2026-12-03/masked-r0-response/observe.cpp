// One original Wilson response. Columns C1 and C13 are the costs of its field-dependent masks.
#include "frozen-geometry.hpp"
#include <fstream>

namespace {
constexpr double q_lo=0.759709271975;
constexpr double m_floor=0.807381953724;
constexpr double slope=19./1000;

struct Mean {
    Q value{};
    double radius=0.,variance=0.;
};
struct Layer {
    Level words;
    double left_score=0.,right_score=0.;
    std::vector<double> square, weight, strength2, moment_lower;
    explicit Layer(int n):square(n),weight(n),strength2(n),moment_lower(n){}
};

struct Observer {
    Geometry g;
    Lattice box;
    std::vector<std::array<int,3>> back;
    std::vector<std::array<long long,2>> table;
    Observer(int side,const std::string& filename):
        g(side),box(side,nt,true),back(g.v) {
        for(int i=0;i<g.v;i++)for(int j=0;j<3;j++) back[g.right[i][j]][j]=i;
        std::ifstream stream(filename);
        long long a,b;
        while(stream>>a>>b) table.push_back({a,b});
        if(table.size()!=14*128+4)throw std::invalid_argument("bad Haar table");
    }
    Mean heat_mean(Q h) const {
        double len=std::sqrt(dot(h,h));
        int j=static_cast<int>(beta*128*len);
        if(j<0 || j+2>=int(table.size()))throw std::range_error("staple length");
        double a=table[std::max(0,j-1)][0]*1e-10;
        double b=table[j+2][1]*1e-10;
        if(len && a)for(double& x:h)x*=a/len;
        else h={};
        return {h,b-a+1e-11,1-b*b-1e-11};
    }

    template<typename Get>
    Q staple(const Field& f,int t,int x,int dim,int sign,const Get& link)const{
        int site=sign>0?x:back[x][dim];
        int neighbour=sign>0?g.right[x][dim]:site;
        int base=t*g.v;
        const Q& a=f[4*(base+site)+dim+1];
        const Q& b=f[4*(base+g.right[site][0])+dim+1];
        return sign>0?mul(mul(a,link(neighbour)),inverse(b)):
                      mul(mul(inverse(a),link(neighbour)),b);
    }
    void measure(const Field& f,int t,Layer& result) const {
        int base=g.v*t, prev=g.v*((t+nt-1)%nt),next=g.v*((t+1)%nt);
        result.words=g.level(f,t,nt);
        result.left_score=result.right_score=0.;
        std::vector<Mean> means(g.v);
        for(int i=0;i<g.v;i++)if((i/g.l%g.l+i/(g.l*g.l))%2)
            means[i]=heat_mean(box.edge_staple(f,4*(base+i)+1));
        auto raw=[&](int j)->const Q&{return f[4*(base+j)+1];};
        auto trial=[&](int j)->const Q&{return means[j].value;};
        for(std::size_t k=0;k<g.color.size();k++){
            int i=g.color[k],ix=g.right[i][0],s=base+i;
            Q field{},mu{},grad{};
            double err=0.,variance=0.;
            for(int dim:{1,2})for(int sign:{-1,1}){
                Q term=staple(f,t,i,dim,sign,raw);
                addq(field,term);
                if(dim==2)addq(grad,term);
                addq(mu,staple(f,t,i,dim,sign,trial));
                int j=sign>0?g.right[i][dim]:back[i][dim];
                err+=means[j].radius;variance+=means[j].variance;
            }
            double length=std::max(0.,std::sqrt(dot(mu,mu))-err-1e-9);
            double moment=std::max(m_floor,variance+length*length-1e-8);
            if(moment>16.0000001)throw std::logic_error("invalid conditional second moment");
            result.weight[k]=slope*(moment-1./64)-1e-12;
            result.strength2[k]=dot(field,field);result.moment_lower[k]=moment;
            const Q& u=f[4*s+1];
            Q hp=mul(mul(f[4*s],f[4*(next+i)+1]),inverse(f[4*(base+ix)]));
            Q hm=mul(mul(inverse(f[4*(prev+i)]),f[4*(prev+i)+1]),f[4*(prev+ix)]);
            double p=dot(u,grad);
            auto force=[&](const Q& h){return beta*(p*dot(u,h)-dot(grad,h))/g.root;};
            double left=force(hm),right=force(hp),mid=3*p/g.root+force(field);
            double value=mid+left+right;
            result.square[k]=value*value;
            result.left_score+=mid+2*left;
            result.right_score+=mid+2*right;
        }
    }
    Arr<8> frame(const Field& f) const {
        std::vector<Layer> layers(nt,Layer(g.color.size()));
        for(int t=0;t<nt;t++)measure(f,t,layers[t]);
        Arr<8> out{};
        for(int t=0;t<nt;t++){
            auto at=[&](int j)->const Layer&{return layers[(nt+t+j)%nt];};
            auto src=[&](int j){return at(j).words.el-at(j+1).words.el+
                (at(j).words.word[0]-at(j+2).words.word[0])/2;};
            double J=(at(0).words.word[0]+at(0).words.word[1])/64;
            out[0]+=( (src(4)-J)*at(0).left_score+(-src(-6)-J)*at(0).right_score )/(2*nt);
            for(std::size_t k=0;k<g.color.size();k++){
                double sq=at(0).square[k],a=at(1).weight[k],b=at(3).weight[k];
                double both=q_lo*(a+b)-a*b-1e-12;
                if(a<=0||both<=0)throw std::logic_error("nonpositive mask cost");
                out[1]+=sq/nt;
                out[2]+=sq/(a*nt);
                out[3]+=sq/(both*nt);
                double scale=1./(nt*g.color.size());
                out[4]+=a*scale;out[5]+=both*scale;
                out[6]+=at(1).strength2[k]*scale;out[7]+=at(1).moment_lower[k]*scale;
            }
        }
        return out;
    }
};
}

#ifndef YM_MASK_FIXTURE
int main(int argc,char** argv){
    if(argc!=4)throw std::invalid_argument("observe L chain mean-table");
    int side=std::stoi(argv[1]),index=std::stoi(argv[2]);
    if((side!=4&&side!=6)||index<0||index>=48)throw std::invalid_argument("frozen job");
    Observer o(side,argv[3]);
    Random rng(64923817650437ULL+1000000007ULL*side+1000003ULL*index);
    Field f=o.box.initialize(rng,index%2);
    for(int j=0;j<320;j++)o.box.sweep(f,beta,rng);
    std::cout<<std::setprecision(17);
    for(int i=0;i<64;i++){
        for(int j=0;j<5;j++)o.box.sweep(f,beta,rng);
        auto v=o.frame(f);
        std::cout<<index<<','<<i;
        for(double x:v)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
#endif
