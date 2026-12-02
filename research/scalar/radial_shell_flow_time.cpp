// SU(2) Wilson flow on one spatial time slice, with compact physically sized square loops.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"

namespace flow_time {
using boundary::Field;
using Vec=std::array<double,3>;
struct Stepper {
    int l,v;
    std::vector<std::array<int,3>> next,prev;
    Field mid,straight;
    explicit Stepper(int side):l(side),v(l*l*l),next(v),prev(v),mid(3*v),straight(3*v){
        for(int s=0;s<v;++s){int stride=1;for(int j=0;j<3;++j){int a=s/stride%l;
            next[s][j]=s+stride*(a==l-1?1-l:1);prev[s][j]=s+stride*(a==0?l-1:-1);stride*=l;}}
    }
    void force_step(const Field& f,const Field& base,Field& out,double dt) const {
        for(int s=0;s<v;++s)for(int i=0;i<3;++i){Q h{};int si=next[s][i];
            for(int j=0;j<3;++j)if(i!=j){int sj=next[s][j],b=prev[s][j];
                Q up=mul(mul(f[3*s+j],f[3*sj+i]),inverse(f[3*si+j]));
                Q down=mul(mul(inverse(f[3*b+j]),f[3*b+i]),f[3*next[b][i]+j]);
                for(int z=0;z<4;++z)h[z]+=up[z]+down[z];}
            int e=3*s+i;double radial=dot(h,f[e]);Q result;
            for(int z=0;z<4;++z)result[z]=base[e][z]+dt*(h[z]-radial*f[e][z]);
            // Quaternion inversion and fixed endpoint gauge transformations are orthogonal linear maps.
            // Projection of this Euclidean midpoint step therefore also respects link reversal exactly.
            out[e]=normalized(result);
        }
    }
    void step(Field& f,double dt){force_step(f,f,mid,dt/2);force_step(mid,f,f,dt);}
    std::array<double,2> magnetic(const Field& f,int width){
        if(width==2)for(int s=0;s<v;++s)for(int i=0;i<3;++i)
            straight[3*s+i]=mul(f[3*s+i],f[3*next[s][i]+i]);
        const Field& wide=width==1?f:straight;double small=0.,large=0.;
        for(int s=0;s<v;++s)for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
            int si=next[s][i],sj=next[s][j];
            small+=1-dot(mul(f[3*s+i],f[3*si+j]),mul(f[3*s+j],f[3*sj+i]));
            if(width==2)large+=1-dot(mul(wide[3*s+i],wide[3*next[si][i]+j]),mul(wide[3*s+j],wide[3*next[sj][j]+i]));
        }
        return {(width==1?small:large)/(3*v),small/(3*v)};
    }
    Field slice(const Field& original,int time) const {
        Field f(3*v);for(int s=0;s<v;++s)for(int j=0;j<3;++j)f[3*s+j]=original[4*(time*v+s)+1+j];return f;
    }
    std::array<double,6> read(Field f,int width,int denom,bool both){
        std::array<double,6> a{};auto p=magnetic(f,width);a[0]=p[0];a[1]=p[1];
        int primary=denom*width*width/8;int end=both?4*primary:primary;
        for(int i=1;i<=end;++i){step(f,1.0/denom);if(i==primary||i==4*primary){auto z=magnetic(f,width);int j=i==primary?2:4;a[j]=z[0];a[j+1]=z[1];}}
        return a;
    }
};

void check(){
    Random rng(7281381971ULL);const int L=6;Stepper gr(L);boundary::Lattice box(L,L,true);auto a=box.initialize(rng,true);int v=gr.v;
    auto f=gr.slice(a,2);Field gau(3*v),perm(3*v),ref(3*v);std::vector<Q> g(v);for(auto& q:g)q=rng.haar();
    for(int s=0;s<v;++s){int x=s%L,y=(s/L)%L,z=s/(L*L),sp=y+L*(x+L*z),sr=(L-x)%L+L*(y+L*z);
        for(int i=0;i<3;++i){gau[3*s+i]=mul(mul(g[s],f[3*s+i]),inverse(g[gr.next[s][i]]));
            perm[3*s+i]=f[3*sp+(i==0?1:(i==1?0:2))];ref[3*s+i]=i==0?inverse(f[3*gr.prev[sr][0]]):f[3*sr+i];}}
    auto split=a;for(int t=0;t<L;++t)for(int s=0;s<v;++s)for(int j=0;j<4;++j)if(t!=2||j==0)split[4*(t*v+s)+j]=rng.haar();
    double err=0.,isol=0.,mon=0.;
    for(int d:{1,2}){auto z=gr.read(f,d,16,true),q=gr.read(gau,d,16,true),p=gr.read(perm,d,16,true),r=gr.read(ref,d,16,true),t=gr.read(gr.slice(split,2),d,16,true);
        for(int k=0;k<6;++k){err=std::max({err,std::abs(z[k]-q[k]),std::abs(z[k]-p[k]),std::abs(z[k]-r[k])});isol=std::max(isol,std::abs(z[k]-t[k]));}
        mon=std::max({mon,z[3]-z[1],z[5]-z[3]});}
    // The transverse Abelian mode of lattice momentum 2pi/L has Wilson diffusion rate 4 sin^2(pi/L).
    double eps=1e-5,rate=4*std::pow(std::sin(std::acos(-1.)/L),2),dt=1./16;
    Field wave(3*v,identity);for(int s=0;s<v;++s){double x=eps*std::cos(2*std::acos(-1.)*(s%L)/L);wave[3*s+1]={std::cos(x),std::sin(x),0.,0.};}
    gr.step(wave,dt);double mode=wave[1][1]/eps,expect=1-dt*rate+dt*dt*rate*rate/2;
    std::cout<<std::setprecision(14)<<"gauge_permutation_reflection "<<err<<" foreign_links "<<isol<<" energy_increase "<<mon<<" free_mode "<<mode<<" expected "<<expect<<std::endl;
    if(err>1e-12||isol!=0||mon>1e-12||std::abs(mode-expect)>2e-9)throw std::logic_error("spatial flow audits");
}

void run(int L,int chain,bool bench){
    if((L!=12&&L!=16&&L!=24)||chain<0||chain>=12)throw std::invalid_argument("side or chain");
    int d=L==24?2:1;bool slow=chain%4>=2;int warm=bench?1:(d==1?(slow?768:512):(slow?1152:768));int records=bench?3:(d==1?192:128);
    double beta=d==1?2.299188:2.510363;std::uint64_t seed=633014278880917ULL+472193843ULL*L+92011793ULL*chain;
    Random heat(seed);boundary::Lattice box(L,L,true);Stepper flow(L);auto f=box.initialize(heat,chain%2);
    for(int i=0;i<warm;++i)box.sweep(f,beta,heat);
    std::cout<<"draw,t,denominator,both,B0,plaquette0,B1,plaquette1,B2,plaquette2\n"<<std::setprecision(16);
    for(int b=0;b<records;++b){for(int k=0;k<(bench?1:4);++k)box.sweep(f,beta,heat);if(b%4!=2)continue;
        bool both=b%8==2,fine=b==2||b==66;
        for(int t=0;t<L;++t){auto orig=flow.slice(f,t);for(int denom:{16,32}){if(denom==32&&!fine)continue;auto val=flow.read(orig,d,denom,both);
            std::cout<<b<<','<<t<<','<<denom<<','<<int(both);for(auto u:val)std::cout<<','<<u;std::cout<<'\n';}}
    }
}
}

int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check")flow_time::check();
    else if(argc==4&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"))flow_time::run(std::stoi(argv[2]),std::stoi(argv[3]),std::string(argv[1])=="bench");
    else throw std::invalid_argument("check or run/bench side chain");
}
