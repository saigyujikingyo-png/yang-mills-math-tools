#define SLAB_LIBRARY
#include "slab.cpp"


namespace hit {
using namespace prefix34;
using Row=std::array<double,16>;
struct Word {
    double value;
    std::vector<int> overlaps;
};
Word insert(const Geometry& g,const Field& f,const Field& avg,int t,int x,int a,int w,int b,int r,bool both) {
    std::vector<int> overlap;
    auto segment=[&](int& p,int axis,int n,bool release) {
        Q val={1,0,0,0};
        for(int i=0;i<n;++i) {
            int e=spatial_edge(g,t,p,axis);
            val=mul(val,(release?avg:f)[e]);
            if(release) {
                overlap.push_back(p);
                int prev=p;
                for(int j=1;j<g.l;++j)prev=g.right[prev][2];
                overlap.push_back(prev);
            }
            p=g.right[p][axis];
        }
        return val;
    };
    int p=x,q=x;
    Q lo=segment(p,a,w,true),ri=segment(p,b,r,false);
    Q le=segment(q,b,r,false),up=segment(q,a,w,both);
    std::sort(overlap.begin(),overlap.end());
    overlap.erase(std::unique(overlap.begin(),overlap.end()),overlap.end());
    return {dot(mul(lo,ri),mul(le,up)),std::move(overlap)};
}
Row observe(const Geometry& g,const Lattice& box,const Field& f,bool fresh) {
    const int l=g.l,n=nt*g.v,w=std::max(1,(l+2)/4),r=std::min(l/2,std::max(2,w)),narrow=std::max(1,(l+4)/8);
    std::vector<local::Link> tab(f.size());Field avg(f.size());
    for(int i=0;i<n;++i)for(int a=1;a<=3;++a) {
        int e=4*i+a;tab[e]=staple(box,f,e);
        for(int j=0;j<4;++j)avg[e][j]=tab[e].h[j]*tab[e].scale;
    }
    std::vector<double> m(nt),raw(nt);
    std::vector<std::array<double,2>> delta(n);
    for(int t=0;t<nt;++t)for(int x=0;x<g.v;++x)for(int a=0;a<2;++a) {
        int site=t*g.v+x,e=spatial_edge(g,t,x,2),sg=1-2*a;
        double four=read_face(g,f,tab,t,x,a)[2],one=dot(gradient(g,f,t,x,a),avg[e]);
        delta[site][a]=sg*(one-four)/g.root;
        m[t]+=sg*four/g.root;raw[t]+=sg*dot(gradient(g,f,t,x,a),f[e])/g.root;
    }
    Row out{};
    for(int t=0;t<nt;++t) {
        out[4]+=raw[t]*raw[wrap(t+2,nt)]/nt;
        for(int j=0;j<3;++j)out[9+j]+=m[t]*m[wrap(t+j+2,nt)]/nt;
        for(int x=0;x<g.v;++x)for(int a=0;a<2;++a)for(int j=0;j<2;++j) {
            Word u=j==0?insert(g,f,avg,t,x,a,w,2,r,true):insert(g,f,avg,t,x,a,r,1-a,narrow,false);
            double fac=(1.-2*a)*u.value/(nt*l*l);
            for(int sign:{-1,1}) {
                int t1=wrap(t+sign,nt),t2=wrap(t+2*sign,nt);
                double corr=0.;
                for(int z:u.overlaps)corr+=delta[t1*g.v+z][a];
                out[2*j]+=fac*(m[t1]+corr)/2;
                out[2*j+1]+=fac*m[t2]/2;
                out[5+2*j]+=fac*raw[t1]/2;
                out[6+2*j]+=fac*raw[t2]/2;
            }
        }
    }
    if(fresh) {
        auto z=slab::measure(g,box,f);
        out[12]=z[5];out[13]=z[11];out[14]=z[10];out[15]=z[8];
    }
    return out;
}
}
int main(int argc,char** argv) {
    using namespace prefix34;
    if(argc==2 && std::string(argv[1])=="--check"){test_geometry();return 0;}
    if(argc!=6)return 2;
    int l=std::stoi(argv[1]),id=std::stoi(argv[2]),nf=std::stoi(argv[3]);
    if((l!=4&&l!=6)||nf<=0||id<0)return 2;
    Random rng(std::stoull(argv[4])+1000000007ULL*l+1000003ULL*id);
    Geometry g(l);Lattice box(l,nt,true);Field f=box.initialize(rng,id%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,rng);
    for(int j=0;j<nf;++j) {
        for(int i=0;i<5;++i)box.sweep(f,beta,rng);
        local::emit(hit::observe(g,box,f,std::stoi(argv[5])!=0));
    }
    return std::cout.good()?0:3;
}
