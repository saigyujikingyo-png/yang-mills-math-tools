// Original isotropic Wilson law. Two time cuts. Independent conditional streams.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"
#include <fstream>
namespace corners {
using boundary::Field;
constexpr int L=6,T=8,V=L*L*L,N=V*T;
constexpr double beta=2.299188;
constexpr int st[4]={V,1,L,L*L};
using Slice=std::array<std::array<double,V>,3>;
using Wave=std::array<Slice,T>;
int plus[N][4],minus_[N][4];
double pot[L][L];
void init() {
    for(int i=0;i<N;i++)for(int j=0;j<4;j++){
        int l=j==0?T:L,d=st[j],n=i/d%l;
        plus[i][j]=i+d*(n+1==l?1-l:1);
        minus_[i][j]=i+d*(n==0?l-1:-1);
    }
    const double k=2*std::acos(-1.)/L;
    for(int i=0;i<L;i++)for(int j=0;j<L;j++) for(int p=0;p<L;p++)for(int q=0;q<L;q++)if(p||q)
        pot[i][j]+=std::cos(k*(p*i+q*j))/(4-2*std::cos(k*p)-2*std::cos(k*q))/(L*L);
}
Q loop(const Field& field,int s,int i,int j,int a,int b){
    const int r=a>0?plus[s][i]:minus_[s][i],u=b>0?plus[s][j]:minus_[s][j];
    auto step=[&](int v,int d,int x){return x>0?field[4*v+d]:inverse(field[4*minus_[v][d]+d]);};
    return mul(mul(step(s,i,a),step(r,j,b)),inverse(mul(step(s,j,b),step(u,i,a))));
}
Q side(const Field& f,int s,int i,int j,int b){
    Q x=loop(f,s,i,j,1,b),y=loop(f,s,i,j,-1,b);
    return {0.,b*(x[1]-y[1])/2,b*(x[2]-y[2])/2,b*(x[3]-y[3])/2};
}
Slice read(const Field& f,int t){
    Slice e,m,w;
    for(int x=0;x<V;x++){
        const int s=t*V+x;
        Q cl[4];
        for(int i=1;i<=3;i++){
            Q a=side(f,s,i,0,1),b=side(f,s,i,0,-1);
            for(int n=0;n<4;n++)cl[i][n]=(a[n]+b[n])*0.5;
        }
        for(int k=1;k<=3;k++){
            int i=k%3+1,j=i%3+1;
            e[k-1][x]=dot(cl[i],cl[j]);
            m[k-1][x]=dot(side(f,s,i,k,1),side(f,s,j,k,1));
        }
    }
    for(int x=0;x<V;x++){
        double d[3];
        for(int k=1;k<=3;k++)d[k-1]=beta*((e[k-1][plus[x][k]]-e[k-1][minus_[x][k]])/2+m[k-1][x]-m[k-1][minus_[x][k]]);
        for(int i=0;i<3;i++)w[i][x]=d[(i+2)%3]-d[(i+1)%3];
    }
    return w;
}
double product(const Slice& a,const Slice& b){
    double r=0;
    for(int i=0;i<3;i++)for(int x=0;x<V;x++)r+=a[i][x]*b[i][x];
    return r/(3*V);
}
Slice corner(Slice a){
    for(int i=0;i<3;i++)for(int j=1;j<=3;j++){
        auto old=a[i];
        double q=i+1==j?.48:.35, w=std::sqrt(1-q*q);
        for(int x=0;x<V;x++)a[i][x]=(old[x]-q*old[plus[plus[x][j]][j]])/w;
    }
    return a;
}
double green(const Slice& a,const Slice& b){
    double v=0;
    for(int i=0;i<3;i++){
        const int j=(i+1)%3+1,k=(i+2)%3+1;
        for(int x=0;x<V;x++){
            double w=0;
            int y=x;
            for(int p=0;p<L;p++){
                int z=y;
                for(int q=0;q<L;q++,z=plus[z][k])w+=pot[p][q]*b[i][z];
                y=plus[y][j];
            }
            v+=w*a[i][x];
        }
    }
    return v/(3*V);
}
std::array<double,3> measure(const Wave& w,int offset,int r){
    std::array<double,3> v{};
    for(int s:{offset,offset+T/2}){
        auto& a=w[(s-r+T)%T];auto& b=w[(s+r)%T];
        v[0]+=product(a,b)/2;v[1]+=product(corner(a),corner(b))/2;v[2]+=green(a,b)/2;
    }
    return v;
}
void run(int index,int frames,int warm,int stride,int inner,unsigned long long seed,bool fixture){
    boundary::Lattice lattice(L,T,true);
    Random outer(seed+1000003ULL*index),a(seed+70000000001ULL+1000003ULL*index),b(seed+150000000019ULL+1000003ULL*index);
    Field f=lattice.initialize(outer,index%2!=0);
    for(int k=0;k<warm;k++)lattice.sweep(f,beta,outer);
    std::cout<<std::setprecision(17);
    for(int n=0;n<frames;n++){
        for(int k=0;k<stride;k++)lattice.sweep(f,beta,outer);
        int offset=(n+index)%4;
        Wave raw{},avg{};
        if(fixture)std::cout.write(reinterpret_cast<const char*>(f.data()),f.size()*sizeof(Q));
        for(int t=0;t<T;t++)if((T+t-offset)%4!=0)raw[t]=read(f,t);
        Field w=f;
        for(int k=0;k<inner;k++){
            for(int t=0;t<T;t++){
                int loc=(T+t-offset)%T;
                Random& rng=loc<4?a:b;
                for(int s=V*t;s<V*(t+1);s++)for(int d=0;d<4;d++)
                    if(!d||loc%4)lattice.update_edge(w,4*s+d,beta,rng);
            }
            for(int t=0;t<T;t++)if((T+t-offset)%4){
                auto wave=read(w,t);
                for(int i=0;i<3;i++)for(int x=0;x<V;x++)avg[t][i][x]+=wave[i][x]/inner;
            }
        }
        if(fixture){
            std::cout.write(reinterpret_cast<const char*>(w.data()),w.size()*sizeof(Q));
            std::cout.write(reinterpret_cast<const char*>(&raw),sizeof(raw));
            std::cout.write(reinterpret_cast<const char*>(&avg),sizeof(avg));
            for(const auto& waves:{&raw,&avg})for(int r:{1,2}){
                auto m=measure(*waves,offset,r);
                std::cout.write(reinterpret_cast<const char*>(m.data()),sizeof(m));
            }
        }else{
            std::cout<<index<<','<<n;
            for(const auto& waves:{&raw,&avg})for(int r:{1,2})for(double x:measure(*waves,offset,r))std::cout<<','<<x;
            std::cout<<'\n';
        }
    }
}
}
int main(int argc,char**argv){
    if(argc!=8)return 1;
    corners::init();
    corners::run(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),std::stoi(argv[5]),std::stoull(argv[6]),std::stoi(argv[7]));
}
