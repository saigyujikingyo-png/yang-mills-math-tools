// Included inside the namespace of the pinned casimir-plane simulator, after net.hpp.
namespace dual_measure {
using Complex=std::complex<double>;
using FaceArray=std::array<std::array<double,V>,3>;
using EdgeArray=std::array<std::array<Q,V>,3>;
using Modes=std::array<Complex,V>;
using Basis=std::array<Modes,24>;
constexpr int cols=216+16;
using Result=std::array<double,cols>;
static_assert(V==64 && side==4 && N==224);
int ix(int i,int d){return (i>>(2*d))%4;}
Complex char_at(int i,int d){
    static constexpr Complex c[4]={{1,0},{0,-1},{-1,0},{0,1}};
    return c[(ix(i,d)+2*(ix(i,(d+1)%3)+ix(i,(d+2)%3)))%4];
}
Q proj(Q v,const Q& u){net::ax(v,-dot(v,u),u);return v;}
struct Cut {
    Basis modes{};
    FaceArray mag[4]{};
    std::array<EdgeArray,3> diff{};
    std::array<Complex,3> base{},baseB{},op[2]{},nested[2][2]{};
    std::array<double,2> same{};
};
using Cuts=std::vector<Cut>;
void fft(Modes& a){
    for(int d=1;d<64;d*=4)for(int i=0;i<64;i++)if((i/d)%4==0){
        Complex x=a[i]+a[i+2*d],y=a[i]-a[i+2*d],z=a[i+d]+a[i+3*d];
        Complex w=Complex(0,-1)*(a[i+d]-a[i+3*d]);
        a[i]=x+z;a[i+d]=y+w;a[i+2*d]=x-z;a[i+3*d]=y-w;
    }
}
void central(Cut& c,const Field& f,int t, double& lambda){
    for(int i=0;i<V;i++)for(int e=0;e<3;e++){
        int d=(e+1)%3,l=(e+2)%3;
        Q u=net::link(f,t,i,e);
        Q s[4]={net::staple(f,t,i,e,d,1),net::staple(f,t,i,e,d,-1),
                net::staple(f,t,i,e,l,1),net::staple(f,t,i,e,l,-1)};
        Q h{};for(auto& v:s)net::ax(h,1,v);
        for(int j=0;j<2;j++){
            int x=j?d:l,m=j?l:d;
            Q a=s[2*j];net::ax(a,-1,s[2*j+1]);a=proj(a,u);
            c.diff[x][e][i]=a;
            c.base[x]-=(beta/4)*char_at(i,x)*dot(a,h);
            lambda+=dot(a,a)/(2*6*V);
            if(j==0){
                double v=dot(u,s[0]);
                c.mag[0][x][i]=v;c.mag[1][x][i]=v*v;
                c.baseB[x]+=char_at(i,x)*v;
            }
            double rect=dot(s[2*j],s[2*j+1]);
            for(int w=0;w<2;w++){
                int q=w?step(i,m,-1):i;
                c.mag[2][x][q]+=rect/4;
                c.mag[3][x][q]+=(dot(s[2*j+w],s[2-2*j])+dot(s[2*j+w],s[3-2*j]))/8;
            }
        }
    }
    for(int x=0;x<3;x++)c.base[x]+=3.*c.baseB[x];
}
std::array<Complex,3> arm_score(const Cut& c,const EdgeArray& el){
    auto s=c.base;
    for(int x=0;x<3;x++)for(int e=0;e<3;e++)if(e!=x)
        for(int i=0;i<V;i++)s[x]-=(beta/2)*char_at(i,x)*dot(c.diff[x][e][i],el[e][i]);
    return s;
}
EdgeArray electric(const Field& f,int t,int sign){
    EdgeArray a{};
    for(int e=0;e<3;e++)for(int i=0;i<V;i++)a[e][i]=net::electric(f,t,i,e,sign);
    return a;
}
void start(Cuts& cuts,Result& row,const Field& f,int off){
    auto orig=net::init(f,off);
    for(int b=0;b<net::centers;b++){
        auto& c=cuts[b];int t=off+4*b;
        double spec=0;central(c,f,t,spec);
        row[216]+=spec/net::centers;
        auto minus=electric(f,t,-1),plus=electric(f,t,1);
        auto left=arm_score(c,minus),right=arm_score(c,plus);
        for(int g=0;g<6;g++){
            int x,y,z;net::labels(g,x,y,z);
            double s[V][2];
            for(int i=0;i<V;i++){
                auto& one=orig[b*net::O+g*V+i];
                Q h=minus[z][i];net::ax(h,1,plus[z][i]);
                double a[4];
                for(int j=0;j<4;j++)a[j]=one.core[j]-beta*dot(one.a[j],h);
                s[i][0]=a[0];s[i][1]=a[2]-a[3]-29*a[0]/64;
            }
            for(int i=0;i<V;i++){
                const Complex u=std::conj(char_at(i,x))*Complex(0,2);
                double old=std::real(u*(left[x]+right[x]))/V;
                double b0=2*std::real(u*c.baseB[x])/V;
                int j=step(i,x,2);double a[3]={old,(s[i][0]-s[j][0])/2,(s[i][1]-s[j][1])/2};
                int id=217;
                for(int k=0;k<3;k++)for(int l=0;l<=k;l++)row[id++]+=a[k]*a[l]/(net::centers*6*V);
                row[223]+=old*b0/(net::centers*6*V);
            }
        }
    }
}
void update(Cuts& cuts,const Field& f,int off,double wt){
    for(int b=0;b<net::centers;b++){
        auto& c=cuts[b];int t=off+4*b;
        for(int r=0;r<2;r++){
            int s=2*r-1;
            auto old=arm_score(c,electric(f,t,s));
            for(int x=0;x<3;x++)c.op[r][x]+=wt*old[x];
            for(int j=0;j<2;j++)for(int x=0;x<3;x++){
                int T=(t+s*(j+1)+N)%N,y=(x+1)%3,z=(x+2)%3;
                Complex fhat=0;
                for(int i=0;i<V;i++){
                    double v=dot(net::staple(f,T,i,z,y,1),net::link(f,T,i,z));
                    c.modes[12+6*r+3*j+x][i]+=wt*v;
                    fhat+=v*char_at(i,x);
                }
                c.nested[r][j][x]+=wt*fhat;
                c.same[j]+=wt*std::real(std::conj(old[x])*fhat)*8/(6*V*V);
            }
        }
    }
}
void finish(Cuts& cuts,Result& res){
    constexpr int groups[3][3]={{0,1,2},{1,3,4},{2,4,5}};
    constexpr int mult[6]={1,4,2,4,4,1};
    static const auto phase=[](){std::array<Complex,8>a{};for(int i=0;i<8;i++)
        a[i]=std::polar(1.,-i*std::acos(-1.)/4);return a;}();
    for(auto& c:cuts){
        for(int m=0;m<12;m++)for(int i=0;i<V;i++)c.modes[m][i]=c.mag[m/3][m%3][i];
        for(auto& a:c.modes)fft(a);
        for(int j=0;j<2;j++){
            res[226+j]+=c.same[j]/net::centers;
            for(int r=0;r<2;r++)for(int x=0;x<3;x++)
                res[224+j]+=std::real(std::conj(c.op[r][x])*c.nested[1-r][j][x])*8/(6*V*V*net::centers);
        }
        for(int p=0;p<V;p++)for(int x=0;x<3;x++)for(int sw=0;sw<2;sw++){
            int y=(x+1+sw)%3,z=3-x-y,k[]={ix(p,0),ix(p,1),ix(p,2)};
            if(k[x]%2==0)continue;
            for(int& t:k)if(t==3)t=-1;
            int j=std::abs(k[y]),l=std::abs(k[z]);if(j>l)continue;
            int a=groups[j][l];
            double weight=(j==l?1.:2.)/(2*net::centers*V*6*2*mult[a]);
            auto center=[&](int d){return phase[(8+k[0]+k[1]+k[2]-k[d])%8];};
            auto h=center(x);
            for(int r=0;r<2;r++){
                Complex u[]={h*c.modes[x][p],center(y)*c.modes[y][p],center(z)*c.modes[z][p],
                  h*c.modes[3+x][p],h*c.modes[6+x][p],h*c.modes[9+x][p],
                  h*c.modes[12+6*r+x][p],h*c.modes[15+6*r+x][p]};
                int id=36*a;
                for(int m=0;m<8;m++)for(int n=0;n<=m;n++){
                    Complex v=m<6?u[m]:h*c.modes[12+6*(1-r)+3*(m-6)+x][p];
                    res[id++]+=weight*std::real(std::conj(u[n])*v);
                }
            }
        }
    }
}
}
