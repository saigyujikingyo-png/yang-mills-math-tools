#pragma once
#include "wilson.hpp"

constexpr int half=5,d=2*half,maxlen=8;
struct V {
    double x,y,z;
    V operator+(V v)const{return {x+v.x,y+v.y,z+v.z};}
    V operator-(V v)const{return {x-v.x,y-v.y,z-v.z};}
    V operator*(double w)const{return {x*w,y*w,z*w};}
    double dot(V v)const{return x*v.x+y*v.y+z*v.z;}
    V cross(V v)const{return {y*v.z-z*v.y,z*v.x-x*v.z,x*v.y-y*v.x};}
};
inline V imag(Q q){return {q.b,q.c,q.d};}
inline Q pure(V v){return {0,v.x,v.y,v.z};}
inline V act(Q q,V v){return imag(q*pure(v)*q.adj());}
using Row=array<double,d>;
using Grad=vector<array<V,d>>;
struct Loop {
    int n=0,j=0,time=0;
    array<int,maxlen> path{};
    int edge(int i) const{return std::abs(path[i])-1;}
    bool inv(int i) const{return path[i]<0;}
    Q link(const Field& u,int i)const{
        Q q=u[edge(i)];return inv(i)?q.adj():q;
    }
    bool plaquette()const{return n==4;}
    // Parallel transport to the base of the word, including the sign
    // of each inverse occurrence. All edges of these loops are distinct.
    Q frames(const Field& u,array<Q,maxlen>& h) const{
        Q p{1,0,0,0};
        for(int i=0;i<n;++i){
            Q q=p*link(u,i);h[i]=inv(i)?q:p;p=q;
        }
        return p;
    }
    double trace(const Field& u)const{
        Q p=link(u,0);
        for(int i=1;i<n;++i)p=p*link(u,i);
        return p.a;
    }
};
struct Basis:Geometry {
    vector<Loop> loops;
    vector<vector<int>> incident;
    Row scale{};
    explicit Basis(int l):Geometry(l),incident(M) {
        constexpr int shapes[][3]={{1,1,0},{1,2,2},{2,1,2},{2,2,3},{1,3,4},{3,1,4}};
        for(auto& shape:shapes)for(int x=0;x<N;++x)
        for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){
            Loop o;
            o.j=(i==0?half:0)+shape[2];o.time=coord(x,0);
            int y=x;
            for(int dir:{i,j,i+4,j+4})for(int h=0;h<shape[(dir%4==j)];++h){
                int k=dir%4;
                if(dir>=4)y=shift(y,k,-1);
                o.path.at(o.n++)=(dir<4?1:-1)*(4*y+k+1);
                if(dir<4)y=shift(y,k,1);
            }
            if(y!=x)throw std::runtime_error("open loop");
            for(int k=0;k<o.n;++k)incident[o.edge(k)].push_back(int(loops.size()));
            loops.push_back(o);
            ++scale[o.j];
            if(o.plaquette())++scale[o.j+1];
        }
        for(auto& t:scale)t=1./std::sqrt(t);
    }
    // Wall separation is two links in time. L=6 is a rounded geometry.
    bool wall(int e)const{
        int t=coord(e/4,0);return e%4 && (t==1||t==L-1);
    }
    Row read(const Field& u,Grad* grad=nullptr,Row* minuslap=nullptr,Row* obs=nullptr)const{
        Row f{};
        if(grad)grad->assign(M,{});
        for(auto& o:loops){
            array<Q,maxlen> h;
            Q p=grad?o.frames(u,h):Q{o.trace(u),0,0,0};
            int j=o.j;
            double t=p.a;
            bool sq=o.plaquette();
            f[j]+=t;
            if(sq)f[j+1]+=t*t;
            if(obs && j<half && (o.time==1||o.time==L-1)){
                (*obs)[j]+=t;if(sq)(*obs)[j+1]+=t*t;
            }
            if(minuslap){
                (*minuslap)[j]+=3*o.n*t;
                if(sq)(*minuslap)[j+1]+=o.n*(8*t*t-2);
            }
            if(grad)for(int k=0;k<o.n;++k){
                auto& line=(*grad)[o.edge(k)];
                V v=act(h[k].adj(),imag(p))*(o.inv(k)?1.:-1.);
                line[j]=line[j]+v*scale[j];
                if(sq)line[j+1]=line[j+1]+v*(2*t*scale[j+1]);
            }
        }
        for(int j=0;j<d;++j){
            f[j]*=scale[j];
            if(minuslap)(*minuslap)[j]*=scale[j];
            if(obs)(*obs)[j]*=scale[j];
        }
        return f;
    }
    void refresh(Field& u,Random& r,double beta)const{
        for(int c:{0,1,2,3,2,1,0})for(int e:groups[c])if(!wall(e)){
            Q s=staple(u,e); double t=s.norm();
            u[e]=t==0?r.haar():r.heat(s*(1./t),t*beta);
        }
    }
};
inline V combine(const array<V,d>& v,const Row& a){
    V f{};
    for(int j=0;j<d;++j)f=f+v[j]*a[j];
    return f;
}
inline double pair(const Row& f,const Row& a){
    double x=0;
    for(int j=0;j<d;++j)x+=f[j]*a[j];
    return x;
}
template<class F>void replay(const Basis& b,int box,int id,F fn){
    std::ifstream in(filename(box,id),std::ios::binary);
    in.exceptions(std::ios::failbit | std::ios::badbit);
    Field u(b.M);
    for(int n=0;n<counts;++n){
        in.read(reinterpret_cast<char*>(u.data()),b.M*sizeof(Q));
        fn(u);
    }
    if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing field");
}
