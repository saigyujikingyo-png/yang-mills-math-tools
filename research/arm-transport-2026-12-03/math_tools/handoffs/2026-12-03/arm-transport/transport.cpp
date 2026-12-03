// Joint and one-colour marginal work, evaluated on the SAME path.
// New scans use the original staple routines. An ordered scan has a reversed adjoint.
#include "ym_four_anchors.hpp"
#include <numeric>
namespace transport {
using namespace fixed_anchor;
constexpr int V=side*side*side;
int flip(int p){return (p%6<3 ? 6-p/6*6 : p/6*6)+p%6;}
struct Run {
    CirclePair b{side,0,0};
    std::vector<int> bulk, even, odd, other;
    Run():other(b.paths.size(),-1) {
        for(int a=0;a<2;++a){
            for(int e:b.bulk[a]) bulk.push_back(e);
            for(int j=0;j<2;++j)for(int c=0;c<2;++c){
                auto &x=b.seams[a][j][c],&y=b.seams[a][j+2][c];
                for(unsigned i=0;i<x.size();++i){
                    other[x[i]]=y[i];
                    (c?odd:even).push_back(x[i]);
                }
            }
        }
        if(odd.size()!=2*V||even.size()!=2*V||bulk.size()!=32*V)throw std::logic_error("free links");
    }
    // Only the diagonal time-link groups are physical. Copy their values into
    // the other stencil so both endpoint actions use the SAME variables.
    void sync(Field& f){
        for(auto &list:{&even,&odd})for(int e:*list) f[other[e]]=f[e];
    }
    Field permute(const Field& f) {
        Field y=f;
        for(int p=0;p<12;++p)std::copy_n(f.begin()+3*V*p,3*V,y.begin()+3*V*flip(p));
        for(unsigned i=0;i<b.groups.size();++i){
            auto u=b.groups[i];if(u.branch>=2)continue;
            int lo=flip(u.lo);
            int j=b.group_num(lo,6*(lo/6)+(lo+1)%6);
            std::copy_n(f.begin()+(36+i)*V,V,y.begin()+(36+j)*V);
        }
        sync(y);
        return y;
    }
    std::array<double,3> action(const Field& f){
        auto x=b.actions(f);
        return {x[0],x[1]+x[2]+x[5]+x[6],x[3]+x[4]+x[7]+x[8]};
    }
    static double norm(Q x){return std::sqrt(dot(x,x));}
    static Q mix(Q x,Q y,double s){
        for(int j=0;j<4;++j)x[j]=beta*((1-s)*x[j]+s*y[j]);
        return x;
    }
    static double logz(const Q& x) {
        // 2 I_1(r)/r on [0,6 beta]. Positive terms, 32nd tail < 1e-16 relative.
        double z=dot(x,x)*.25,p=1;
        for(int i=32;i>=1;--i)p=1+z*p/(i*(i+1));
        return std::log(p);
    }
    void update(Field& f,int e,const Q& x,Random& r){
        b.draw(f[e],x,norm(x),1,r);f[other[e]]=f[e];
    }
    void sweep(Field& f,double s,bool backwards,Random& r){
        for(int j=1;j<9;++j)b.weights[j]=(j-1)%4<2?1-s:s;
        auto bd=[&](int e){
            Q h=b.staple<true>(f,e);
            b.draw(f[e],h,norm(h),beta,r);
        };
        auto ev=[&](int e){
            auto x=mix(b.staple<false>(f,e),b.staple<false>(f,other[e]),s);
            update(f,e,x,r);
        };
        if(!backwards){for(int e:bulk)bd(e);for(int e:even)ev(e);}
        else{
            for(auto i=even.rbegin();i!=even.rend();++i)ev(*i);
            for(auto i=bulk.rbegin();i!=bulk.rend();++i)bd(*i);
        }
    }
    void path(const Field& f0,int root,int K,int arm,bool backwards){
        Random r(7949181513233907ULL+10473419ULL*root+207107ULL*K+301013003ULL*arm);
        Field f=f0;
        int dir=backwards?-1:1;
        long double work=0,marg=0,loss=0;
        for(int i=0;i<K;++i) {
            double s=double(backwards?K-i:i)/K,t=double(backwards?K-i-1:i+1)/K;
            long double w=0,m=0,ell=0;
            for(int e:odd){
                Q a=b.staple<false>(f,e),z=b.staple<false>(f,other[e]);
                Q x=mix(a,z,s),y=mix(a,z,t);
                if(i!=0)update(f,e,x,r); // independent last odd Gibbs of previous level
                w+=dot(f[e],y)-dot(f[e],x);
                double l=logz(x),u=logz(y);
                m+=u-l;ell+=.5*(l+u)-logz(mix(a,z,.5*(s+t)));
                if(i+1<K)update(f,e,y,r); // first odd Gibbs of next level
            }
            if(i==0){
                auto a=action(f0);
                if(std::abs(w-(t-s)*beta*(a[2]-a[1]))>1e-7)throw std::logic_error("work sign");
            }
            if(ell < -1e-10)throw std::logic_error("star convexity");
            work+=w;marg+=m;loss+=ell;
            if(i+1<K)sweep(f,t,backwards,r);
        }
        if(extract(f,side)!=extract(f0,side)) throw std::logic_error("moved physical anchor");
        double h=-std::tanh(.5*double(marg)*dir);
        int sign=r.uniform()<.5*(1+h)?1:-1;
        std::cout<<root<<','<<dir<<','<<K<<','<<arm<<','<<double(work)<<','
                 <<double(marg)<<','<<double(loss)<<','<<sign<<'\n';
    }
    void run(int id,const std::string& filename,int K,int count) {
        Field f(b.paths.size());
        std::ifstream in(filename,std::ios::binary);
        if(!in.read(reinterpret_cast<char*>(f.data()),sizeof(Q)*f.size())||
           in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("bad full field");
        sync(f);
        auto y=permute(f);
        if(permute(y)!=f)throw std::logic_error("involution");
        auto x=action(f),z=action(y);
        if(std::abs(x[0]-z[0])+std::abs(x[1]-z[2])+std::abs(x[2]-z[1])>2e-7)
            throw std::logic_error("relabelling");
        Random coin(41002822434809ULL+171034019ULL*id);
        bool backwards=coin.uniform()<.5;
        for(int j=0;j<count;++j)path(backwards?y:f,id,K,j,backwards);
    }
};
}
int main(int argc,char** argv){
    if(argc!=5)throw std::invalid_argument("root file levels branches");
    std::cout<<std::setprecision(17);
    transport::Run r;
    r.run(std::stoi(argv[1]),argv[2],std::stoi(argv[3]),std::stoi(argv[4]));
}
