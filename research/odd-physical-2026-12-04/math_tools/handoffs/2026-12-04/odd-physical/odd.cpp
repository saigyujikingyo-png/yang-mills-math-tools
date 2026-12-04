#define SLAB_LIBRARY
#include "../weak-plane/slab.cpp"

namespace odd36 {
using namespace prefix34;
using Row=std::array<double,41>;
struct Rect { double raw,hit; };
Rect ring(const Geometry& g,const Field& field,const Field& avg,int t,int x,int a,int w,int r) {
    auto line=[&](const Field& v,int p,int axis,int n){
        Q q={1,0,0,0};
        for(int i=0;i<n;++i) {q=mul(q,v[spatial_edge(g,t,p,axis)]);p=g.right[p][axis];}
        return q;
    };
    int right=x,up=x;
    for(int j=0;j<w;++j)right=g.right[right][a];
    for(int j=0;j<r;++j)up=g.right[up][2];
    Q side=line(field,right,2,r),left=line(field,x,2,r);
    auto face=[&](const Field& v){return dot(mul(line(v,x,a,w),side),mul(left,line(v,up,a,w)));};
    return {face(field),face(avg)};
}
Row read(const Geometry& g,const Lattice& box,const Field& field) {
    const int l=g.l,v=g.v,n=nt*v,w=std::max(1,(l+2)/4),r=std::min(l/2,std::max(2,w)),s=std::max(1,(l+4)/8);
    const double scale=1./n;
    std::vector<local::Link> tab(field.size());Field avg(field.size());
    for(int t=0;t<nt*v;++t)for(int a=1;a<=3;++a){
        int k=4*t+a;tab[k]=staple(box,field,k);
        for(int j=0;j<4;++j)avg[k][j]=tab[k].h[j]*tab[k].scale;
    }
    std::vector<double> raw(n),full(n);
    std::vector<std::array<double,2>> delta(n);
    std::vector<std::array<Rect,2>> rings(n);
    auto zshift=[&](int site,int d){return wrap(site/(l*l)+d,l)*l*l+site%(l*l);};
    for(int t=0;t<nt;++t)for(int x=0;x<v;++x)for(int a=0;a<2;++a){
        const int i=t*v+x,e=spatial_edge(g,t,x,2),sg=1-2*a;
        auto q=read_face(g,field,tab,t,x,a);
        raw[i]+=sg*q[0];full[i]+=sg*q[2];
        delta[i][a]=sg*(dot(gradient(g,field,t,x,a),avg[e])-q[2]);
        rings[i][a]=ring(g,field,avg,t,x,a,w,r);
    }
    Row out{};
    for(int t=0;t<nt;++t)for(int x=0;x<v;++x) {
        const int i=t*v+x,ix=t*v+g.right[x][0];
        std::array<double,6> obs{},integ{};
        std::array<std::array<double,2>,2> adjust{};
        for(int a=0;a<2;++a) {
            int xp=x,xm=x;
            for(int j=0;j<s;++j)xp=g.right[xp][1-a];
            for(int j=s;j<l;++j)xm=g.right[xm][1-a];
            Rect o=rings[i][a],p=rings[t*v+xp][a],m=rings[t*v+xm][a];
            double pr=(p.raw+m.raw)/2,pi=(p.hit+m.hit)/2,sg=1.-2*a;
            obs[0]+=sg*o.raw;obs[1]+=sg*pr;obs[2]+=sg*o.raw*pr;obs[3]+=sg*p.raw*m.raw;
            integ[0]+=sg*o.hit;integ[1]+=sg*pi;integ[2]+=sg*(o.hit*pr+o.raw*pi)/2;
            integ[3]+=sg*(p.hit*m.raw+p.raw*m.hit)/2;
            adjust[0][a]=sg*o.hit;adjust[1][a]=sg*o.hit*pr/2;
        }
        obs[4]=raw[i];obs[5]=raw[ix];integ[4]=full[i];integ[5]=full[ix];
        for(int j=0,pos=0;j<6;++j)for(int k=j;k<6;++k)out[pos++]+=scale*obs[j]*obs[k];
        const std::array<int,4> off={s,s-1,-s,-s-1};
        std::array<double,2> mneg{},mpos{},uneg{},upos{};
        for(int j=0;j<2;++j)for(int dir:{-1,1}) {
            int at=wrap(t+dir*(j+1)*s,nt)*v;
            double mother=(full[at+x]+full[at+zshift(x,-1)])/2,child=0.;
            std::array<double,2> ab{};
            for(int k=0;k<4;++k) {
                int d=wrap(off[k],l),p=at+zshift(x,off[k]);double sign=k<2?.5:-.5;
                child+=sign*full[p];
                if(j==0&&s==1&&(d==0||d==l-1||d==r||d==r-1))
                    for(int a=0;a<2;++a)ab[a]+=sign*delta[p][a];
            }
            for(int k=0;k<6;++k){
                double u=(k>=4&&j==0&&s==1?obs[k]:integ[k])*child;
                if(k==0||k==2)for(int a=0;a<2;++a)u+=adjust[k/2][a]*ab[a];
                out[21+2*k+j]+=scale*u/2;
            }
            if(dir<0){mneg[j]=mother;uneg[j]=child;}else{mpos[j]=mother;upos[j]=child;}
        }
        auto gram=[&](int q,const std::array<double,2>& m,const std::array<double,2>& p){
            out[q]+=scale*m[0]*p[0];out[q+1]+=scale*(m[0]*p[1]+m[1]*p[0])/2;out[q+2]+=scale*m[1]*p[1];};
        gram(33,mneg,mpos);gram(36,uneg,upos);
        out[39]+=scale*raw[i]*(full[wrap(t-1,nt)*v+x]+full[wrap(t+1,nt)*v+x])/2;
        out[40]+=scale*full[wrap(t-1,nt)*v+x]*full[wrap(t+1,nt)*v+x];
    }
    return out;
}
}
int main(int argc,char** argv){
    using namespace prefix34;
    if(argc==2 && std::string(argv[1])=="--check"){test_geometry();return 0;}
    if(argc!=5)return 2;
    int l=std::stoi(argv[1]),id=std::stoi(argv[2]),nf=std::stoi(argv[3]);
    if((l!=4&&l!=6)||id<0||nf<=0)return 2;
    Random rng(std::stoull(argv[4])+1000000007ULL*l+1000003ULL*id);
    Geometry g(l);Lattice box(l,nt,true);Field field=box.initialize(rng,id%2);
    for(int j=0;j<320;++j)box.sweep(field,beta,rng);
    for(int j=0;j<nf;++j){
        for(int step=0;step<5;++step)box.sweep(field,beta,rng);
        local::emit(odd36::read(g,box,field));
    }
    return std::cout.good()?0:3;
}
