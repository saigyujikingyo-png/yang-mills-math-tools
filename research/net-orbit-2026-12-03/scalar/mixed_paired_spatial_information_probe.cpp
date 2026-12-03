// Opposite, genuine spatial slices on ordinary four-dimensional periodic Wilson fields.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "mixed_paired_free_arc_boundary.cpp"

namespace spatial_info {
using Field=std::vector<Q>;
constexpr int blocks=216,entries=5*blocks+3;
struct SpatialGrid {
    int l,v;
    std::vector<std::array<int,3>> plus,minus;
    explicit SpatialGrid(int size):l(size),v(l*l*l),plus(v),minus(v){
        for(int x=0;x<v;++x)for(int i=0,step=1;i<3;++i,step*=l){
            int p=x/step%l;plus[x][i]=x+step*(p==l-1?1-l:1);
            minus[x][i]=x+step*(p==0?l-1:-1);
        }
    }
    int shift(int x,int axis,int dist)const{
        for(int k=0;k<dist;++k)x=plus[x][axis];return x;
    }
    void smear(Field& a,int steps)const{
        Field next(a.size());
        for(int k=0;k<steps;++k){
            for(int x=0;x<v;++x)for(int i=0;i<3;++i){
                Q h=a[3*x+i];for(double& p:h)p*=4;
                for(int j=0;j<3;++j)if(j!=i){
                    int y=minus[x][j];
                    Q f=mul(mul(a[3*x+j],a[3*plus[x][j]+i]),inverse(a[3*plus[x][i]+j]));
                    Q b=mul(mul(inverse(a[3*y+j]),a[3*y+i]),a[3*plus[y][i]+j]);
                    for(int u=0;u<4;++u)h[u]+=f[u]+b[u];
                }
                next[3*x+i]=dot(h,h)>1e-26?normalized(h):a[3*x+i];
            }
            a.swap(next);
        }
    }
};

class Features {
    SpatialGrid fine,common;
    int h;
    std::array<std::vector<std::array<int,4>>,3> destination;
    std::array<std::vector<std::array<int,3>>,3> jump;
    static int block(int x){return (x%12)/2+6*((x/12%12)/2)+36*(x/144/2);}
    void measure(const Field& a,int scale,std::array<double,entries>& out)const{
        const int side=2+scale,v=common.v;
        Field line(3*v);
        for(int x=0;x<v;++x)for(int i=0;i<3;++i){
            Q w=identity;int y=x;
            for(int k=0;k<side;++k){w=mul(w,a[3*y+i]);y=common.plus[y][i];}
            line[3*x+i]=w;
        }
        for(int x=0;x<v;++x)for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
            int ax=3-i-j;
            int channel=scale==0?0:scale==2?4:1+ax;
            const auto& hops=jump[scale][x];
            double w=dot(mul(line[3*x+i],line[3*hops[i]+j]),mul(line[3*x+j],line[3*hops[j]+i]));
            double factor=scale==1?1./32:1./96;
            for(int cell:destination[scale][3*x+ax])out[channel*blocks+cell]+=w*factor;
        }
        if(scale==1)for(int i=0,step=1;i<3;++i,step*=12)for(int x=0;x<v;++x)if((x/step)%12==0){
            Q w=identity;int y=x;
            for(int j=0;j<12;++j){w=mul(w,a[3*y+i]);y=common.plus[y][i];}
            out[5*blocks+i]+=w[0]/144;
        }
    }
public:
    explicit Features(int m):fine(2*m),common(12),h(m/6){
        for(int s=0;s<3;++s){
            int r=s+2;
            destination[s].resize(3*common.v);jump[s].resize(common.v);
            for(int x=0;x<common.v;++x){
                for(int i=0;i<3;++i)jump[s][x][i]=common.shift(x,i,r);
                for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){
                    int c=common.shift(common.shift(x,i,r/2),j,r/2),n=3-i-j;
                    for(int a=0;a<2;++a)for(int b=0;b<2;++b)
                        destination[s][3*x+n][2*a+b]=block(common.shift(common.shift(c,i,a*(r%2)),j,b*(r%2)));
                }
            }
        }
    }
    std::array<double,entries> slice(Field a)const{
        fine.smear(a,h*h);
        Field co(3*common.v);
        if(h==1)co.swap(a);
        else for(int x=0;x<common.v;++x){
            int source=h*((x%12)+fine.l*((x/12)%12+fine.l*(x/144)));
            for(int i=0;i<3;++i)co[3*x+i]=mul(a[3*source+i],a[3*fine.plus[source][i]+i]);
        }
        std::array<double,entries> ans{};
        common.smear(co,2);measure(co,0,ans);
        common.smear(co,6);measure(co,1,ans);
        common.smear(co,16);measure(co,2,ans);
        return ans;
    }
    std::array<double,entries> snapshot(const Field& full,int t)const{
        Field a(3*fine.v);
        for(int x=0;x<fine.v;++x)for(int i=0;i<3;++i)a[3*x+i]=full[4*(t*fine.v+x)+1+i];
        return slice(std::move(a));
    }
    void check()const{
        Random rng(851186107591ULL);
        auto id=slice(Field(3*fine.v,identity));double error=0;
        for(double z:id)error=std::max(error,std::abs(z-1));
        Field a(3*fine.v),gauged(a.size()),rot(a.size());
        std::vector<Q> g(fine.v);
        for(auto& q:a)q=rng.haar();for(auto& q:g)q=rng.haar();
        for(int x=0;x<fine.v;++x){
            int l=fine.l,p=x/(l*l)+l*((x/l)%l+l*(x%l));
            for(int i=0;i<3;++i){
                Q v=mul(mul(g[x],a[3*x+i]),inverse(g[fine.plus[x][i]]));
                if(i==1&&x/l%l==0)for(double& z:v)z=-z;
                gauged[3*x+i]=v;
                rot[3*p+2-i]=a[3*x+i];
            }
        }
        auto A=slice(a),G=slice(gauged),R=slice(rot);
        for(int c=0;c<5;++c)for(int x=0;x<blocks;++x){
            int y=x/36+6*((x/6)%6+6*(x%6));
            int rc=(c==0||c==4)?c:4-c;
            error=std::max(error,std::abs(A[c*blocks+x]-G[c*blocks+x]));
            error=std::max(error,std::abs(A[c*blocks+x]-R[rc*blocks+y]));
        }
        for(int i=0;i<3;++i){
            error=std::max(error,std::abs(A[5*blocks+i]-(i==1?-1:1)*G[5*blocks+i]));
            error=std::max(error,std::abs(A[5*blocks+i]-R[5*blocks+2-i]));
        }
        if(error>2e-11)throw std::logic_error("identity, gauge, center or cubic covariance failed");
        std::cout<<"L "<<fine.l<<" identity/gauge/center/axis max "<<error<<'\n';
    }
};

void run(int m,int c,bool bench){
    if((m!=6&&m!=12)||c<0||c>=24)throw std::invalid_argument("physical geometry or chain");
    int l=2*m,warm=m==6?(c%4<2?640:1024):(c%4<2?768:1280);
    int count=m==6?384:256,half=m/2;
    if(bench){warm=1;count=2;}
    double beta=m==6?2.299188:2.510363;
    std::uint64_t seed=7103971025943ULL+246073171ULL*m+48192481ULL*c;
    Random heat(seed),origins(seed+931573119101ULL);
    boundary::Lattice box(l,m,true);Features features(m);
    Field u=box.initialize(heat,c%2);
    std::cerr<<"sweep,spatial_magnet\n"<<std::setprecision(15);
    for(int j=0;j<warm;++j){
        box.sweep(u,beta,heat);
        if((j+1)%128==0){
            auto values=box.magnetic(u);double total=0;for(double z:values)total+=z;
            std::cerr<<j+1<<','<<total/m<<'\n';
        }
    }
    std::vector<float> row(3+2*entries);
    for(int d=0;d<count;++d){
        for(int j=0;j<4;++j)box.sweep(u,beta,heat);
        int o0=int(half*origins.uniform()),o1=(o0+1+int((half-1)*origins.uniform()))%half;
        for(int offset:{o0,o1}){
            row[0]=d;row[1]=offset;row[2]=offset+half;
            for(int arm=0;arm<2;++arm){
                auto val=features.snapshot(u,offset+arm*half);
                for(int i=0;i<entries;++i)row[3+arm*entries+i]=static_cast<float>(val[i]);
            }
            std::cout.write(reinterpret_cast<const char*>(row.data()),std::streamsize(row.size()*sizeof(float)));
        }
    }
    if(!std::cout)throw std::runtime_error("short output");
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){spatial_info::Features(6).check();spatial_info::Features(12).check();}
    else if(argc==4&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"))
        spatial_info::run(std::stoi(argv[2]),std::stoi(argv[3]),std::string(argv[1])=="bench");
    else throw std::invalid_argument("check or run/bench m chain");
}
