// Diagnostic only. L=3,6. Space cube, 2L temporal sites, all flux flips.
#define main original_slab_main
#include "../../../../slabs/heatbath.cpp"
#undef main
#include <cassert>
using Fld=std::vector<Q>;
using Vec=std::array<double,24>;
struct Term{int i,j,k,bit;bool seam;};
struct FaceC{Loop edges;int bit;};
void put(Fld& u,int e,Q q){u[e]=q;u[e^1]=inverse(q);}
double face(const Fld& u,const Loop& p){
    return dot(mul(u[p[0]],u[p[1]]),mul(u[p[3]^1],u[p[2]^1]));
}
double sg(int z,int bit){return z&bit?-1.:1.;}
double logZ2(double sq){
    double t=1,s=1;
    for(int i=1;i<=52;++i){t*=sq/(4*i*(i+1));s+=t;if(t<1e-17*s)break;}
    return std::log(s);
}
double lse(const Vec& a,int tag,bool matching){
    double m=-1e305,r=0;
    for(int i=0;i<24;++i) if((i/8==tag)==matching)m=std::max(m,a[i]);
    for(int i=0;i<24;++i) if((i/8==tag)==matching)r+=std::exp(a[i]-m);
    return m+std::log(r);
}
double logOdds(const Vec& a,int tag){return lse(a,tag,false)-lse(a,tag,true);}
struct Geometry {
    int L,N,V,links,colors;
    double beta;
    std::vector<std::array<Term,6>> stars;
    std::vector<FaceC> last,all;
    std::array<std::vector<int>,3> mask;
    int at(int t,int x,int i)const{return 2*(4*(t*V+x)+i);}
    int shift(int x,int i)const{
        int step=i==1?1:i==2?L:L*L;
        return x+step*((x/step)%L==L-1?1-L:1);
    }
    int rot(int x)const{return (x%L)*L+((x/L)%L)*L*L+x/(L*L);}
    Geometry(int l,int q): L(l),N(2*l),V(l*l*l),links(4*V*N),colors(l%2?3:2),
        beta(l==3?2.299188:2.510363),stars(links){
        assert(L==3||L==6);
        std::vector<int> counts(links);
        auto add=[&](Loop p,int bit,bool seam){
            all.push_back({p,bit});
            if(seam)last.push_back({p,bit});
            for(int j=0;j<4;++j){
                int e=p[j]/2,a=p[(j+1)%4],b=p[(j+2)%4],c=p[(j+3)%4];
                assert(counts[e]<6);
                stars[e][counts[e]++]=(p[j]&1)?Term{a,b,c,bit,seam}:Term{c^1,b^1,a^1,bit,seam};
            }
        };
        for(int t=0;t<N;++t)for(int x=0;x<V;++x){
            if(t==N-1)mask[(x%L+(x/L)%L+x/(L*L))%colors].push_back(at(t,x,0)/2);
            for(int i=1;i<=3;++i){
                for(int j=i+1;j<=3;++j)
                    add({at(t,x,i),at(t,shift(x,i),j),at(t,shift(x,j),i)^1,at(t,x,j)^1},0,false);
                int y=x,j=i;bool seam=t==N-1;
                if(seam)for(int k=0;k<q;++k){y=rot(y);j=j%3+1;}
                add({at(t,x,i),at(t,shift(x,i),0),at((t+1)%N,y,j)^1,at(t,x,0)^1},
                    seam && shift(x,i)<x ? (1<<(i-1)):0,seam);
            }
        }
        for(int t:counts)assert(t==6);
        for(int k=0;k<colors;++k){
            std::vector<int> hit(links);for(int e:mask[k])hit[e]=1;
            for(auto p:last){int m=0;for(int e:p.edges)m+=hit[e/2];assert(m<=1);}
        }
    }
    Q field(const Fld& u,int e,int z,double lambda=1)const{
        Q h{};
        for(auto a:stars[e]){
            Q v=mul(mul(u[a.i],u[a.j]),u[a.k]);
            for(int j=0;j<4;++j)h[j]+=sg(z,a.bit)*(a.seam?lambda:1.)*v[j];
        }
        return h;
    }
    void update(Fld& u,int e,int z,Random& rng,double lambda=1)const{
        auto h=field(u,e,z,lambda);
        double b=std::sqrt(dot(h,h));
        put(u,2*e,b>0?mul(normalized(h),rng.central(beta*b)):rng.haar());
    }
    double sum(const Fld& u,int z,bool only)const{
        double a=0;
        for(auto p:only?last:all)a+=sg(z,p.bit)*face(u,p.edges);
        return a;
    }
    void logs(const Fld& u,int q,int color,Vec& raw,Vec& blocked)const{
        double strips[5]={};
        for(auto p:last)strips[p.bit]+=beta*face(u,p.edges);
        for(int z=0;z<8;++z){
            int i=q*8+z;
            raw[i]=strips[0]+sg(z,1)*strips[1]+sg(z,2)*strips[2]+sg(z,4)*strips[4];
            double a=raw[i];
            for(int e:mask[color]){
                auto h=field(u,e,z);
                a+=logZ2(beta*beta*dot(h,h))-beta*dot(h,u[2*e]);
            }
            blocked[i]=a;
        }
    }
    void check(Random& rng,int q)const{
        Fld u(2*links);
        for(int i=0;i<links;++i)put(u,2*i,rng.haar());
        int z=q*3+1;
        std::vector<double> change(links);
        Fld v(2*links);
        for(int i=0;i<links;++i)put(v,2*i,rng.haar());
        for(auto p:all){
            double x=face(u,p.edges);
            for(int e:p.edges){
                e&=~1;Q old=u[e];put(u,e,v[e]);
                change[e/2]+=sg(z,p.bit)*(face(u,p.edges)-x);
                put(u,e,old);
            }
        }
        for(int e=0;e<links;++e){
            auto h=field(u,e,z);
            assert(std::abs(dot(h,v[2*e])-dot(h,u[2*e])-change[e])<1e-11);
        }
        for(int color=0;color<colors;++color){
            Vec a{},b{},c{},d{};
            logs(u,q,color,a,b);
            for(int i=0;i<8;++i)assert(std::abs(a[8*q+i]-beta*sum(u,i,true))<1e-10);
            for(int e:mask[color])put(u,2*e,rng.haar());
            logs(u,q,color,c,d);
            for(int i=0;i<8;++i)assert(std::abs(b[8*q+i]-d[8*q+i])<1e-10);
        }
    }
};
#ifndef SEAM_DRIVER
int main(int argc,char** argv){
    if(argc!=3)return 2;
    int L=std::stoi(argv[1]),c=std::stoi(argv[2]);assert(c>=0&&c<6);
    Geometry box[3]={{L,0},{L,1},{L,2}};
    Random audit(1917313);
    for(int i=0;i<3;++i)box[i].check(audit,i);
    Random rng(2026120308000ULL+100*L+c);
    Fld u(2*box[0].links);
    for(int i=0;i<box[0].links;++i)put(u,2*i,c%2?rng.haar():identity);
    int label=8*(c/2);
    std::cout<<std::setprecision(17);
    for(int sweep=0;sweep<256;++sweep){
        int q=label/8,z=label%8;
        const auto& g=box[q];
        bool rev=rng.uniform()<.5;
        for(int i=0;i<g.links;++i)g.update(u,rev?g.links-1-i:i,z,rng);
        int col=int(rng.uniform()*g.colors);
        Vec a{},b{};
        for(int i=0;i<3;++i)box[i].logs(u,i,col,a,b);
        int pick=-1;double best=-1e305;
        for(int i=0;i<24;++i){
            double y=std::max(rng.uniform(),std::numeric_limits<double>::min());
            double w=b[i]-std::log(-std::log(y));
            if(w>best){best=w;pick=i;}
        }
        if(sweep>=128)std::cout<<sweep<<" "<<label<<" "<<pick<<" "<<col<<" "
            <<logOdds(a,q)<<" "<<logOdds(b,q)<<" "<<logOdds(a,0)<<" "<<logOdds(b,0)
            <<" "<<g.sum(u,z,false)/g.all.size()<<'\n';
        label=pick;
        for(int e:g.mask[col])box[label/8].update(u,e,label%8,rng);
    }
}
#endif
