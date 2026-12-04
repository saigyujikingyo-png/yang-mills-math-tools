// Inserted inside namespace mirror of the pinned casimir-plane generator.
// The outer field and every random draw are read only.
namespace net {
static_assert(side==4 && N==224);
constexpr int centers=N/4, O=6*V, count=O*centers, nout=18+48+80+8;
struct One {
    std::array<Q,4> a{};
    double core[4]{}, v[2][3]{}, odd[2][3]{}, s[2][4]{}, same[2][4][2]{};
};
using Table=std::vector<One>;
using Data=std::array<double,nout>;
inline void ax(Q& u,double c,const Q& v){
    for(int k=0;k<4;k++) u[k]+=c*v[k];
}
inline Q link(const Field& f,int t,int x,int j){
    return f[4*(V*t+x)+j+1];
}
inline Q along(const Field& f,int t,int x,int d,int a){
    return a==1?link(f,t,x,d):inverse(link(f,t,step(x,d,-1),d));
}
inline Q lift(const Field& f,int t,int x,int z,int d,int a,Q mid){
    return mul(mul(along(f,t,x,d,a),mid),inverse(along(f,t,step(x,z,1),d,a)));
}
inline Q staple(const Field& f,int t,int x,int z,int d,int a){
    return lift(f,t,x,z,d,a,link(f,t,step(x,d,a),z));
}
inline Q electric(const Field& f,int t,int x,int z,int sign){
    int q=(t+sign+N)%N;
    int b=V*(sign==1?t:q);
    Q l=f[4*(b+x)], r=f[4*(b+step(x,z,1))], y=link(f,q,x,z);
    return sign>0 ? mul(mul(l,y),inverse(r)) : mul(mul(inverse(l),y),r);
}
inline void setup(const Field& f,int t,int i,int x,int y,int z,One& v){
    Q e=link(f,t,i,z),h{};
    for(int a:{-1,1}){
        auto sx=staple(f,t,i,z,x,a);
        ax(h,1,sx);
        auto sy=staple(f,t,i,z,y,a);
        ax(h,1,sy);
        int ix=step(i,x,a),iy=step(i,y,a);
        for(int b:{-1,1}){
            Q cy=staple(f,t,ix,z,y,b),cx=staple(f,t,iy,z,x,b);
            double py=dot(cy,link(f,t,ix,z)), px=dot(cx,link(f,t,iy,z));
            double w=a*b*.25;
            ax(v.a[0],w,lift(f,t,i,z,x,a,cy));
            ax(v.a[1],w*py,sx);
            ax(v.a[2],w,lift(f,t,i,z,y,a,cx));
            ax(v.a[3],w*px,sy);
            if(b==1) v.v[0][0]+=a*py;
            v.odd[0][0]+=2*w*py;
        }
    }
    v.v[1][0]=v.v[0][0];
    v.odd[1][0]=v.odd[0][0];
    for(int j=0;j<4;j++){
        double r=dot(e,v.a[j]);
        ax(v.a[j],-r,e);
        v.core[j]=3*r-beta*dot(h,v.a[j]);
    }
}
inline void labels(int g,int& x,int& y,int& z){
    x=g/2;y=(x+1+g%2)%3;z=3-x-y;
}
Table init(const Field& f,int off){
    Table a(count);
    for(int b=0;b<centers;b++)for(int g=0;g<6;g++){
        int x,y,z;labels(g,x,y,z);
        for(int i=0;i<V;i++) setup(f,off+4*b,i,x,y,z,a[b*O+g*V+i]);
    }
    return a;
}
void update(const Field& f,int off,Table& table,double scale){
    for(int b=0;b<centers;b++)for(int r=0;r<2;r++){
        int t=off+4*b,sign=2*r-1;
        double pl[2][3][V];
        for(int j=0;j<2;j++)for(int x=0;x<3;x++){
            int T=(t+(j+1)*sign+N)%N,y=(x+1)%3,z=(x+2)%3;
            for(int i=0;i<V;i++) pl[j][x][i]=dot(staple(f,T,i,z,y,1),link(f,T,i,z));
        }
        Q el[3][V];
        for(int z=0;z<3;z++)for(int i=0;i<V;i++) el[z][i]=electric(f,t,i,z,sign);
        for(int g=0;g<6;g++){
            int x,y,z;labels(g,x,y,z);
            for(int i=0;i<V;i++){
                One& v=table[b*O+g*V+i];
                int p=step(i,x,1),q=step(i,x,-1);
                double u[2];
                for(int j=0;j<2;j++){
                    double *m=pl[j][x],plus=m[p]-m[q],minus=m[step(p,y,-1)]-m[step(q,y,-1)];
                    u[j]=(plus-minus)*.5;
                    v.v[r][j+1]+=scale*plus;
                    v.odd[r][j+1]+=scale*u[j];
                }
                for(int a=0;a<4;a++){
                    double h=v.core[a]-2*beta*dot(v.a[a],el[z][i]);
                    v.s[r][a]+=scale*h;
                    for(int j=0;j<2;j++) v.same[r][a][j]+=scale*h*u[j];
                }
            }
        }
    }
}
Data aggregate(const Table& table){
    Data out{};
    for(int b=0;b<centers;b++)for(int g=0;g<6;g++)for(int i=0;i<V;i++){
        int x=g/2;
        auto& a=table[b*O+g*V+i];
        auto& c=table[b*O+g*V+step(i,x,2)];
        for(int r=0;r<2;r++){
            int id=0,l=1-r;
            for(int q=0;q<2;q++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)
                out[id++]+=q?a.odd[r][j]*a.odd[l][k]:a.v[r][j]*a.v[l][k];
            for(int q=0;q<4;q++)for(int h=0;h<4;h++)for(int j=0;j<3;j++){
                double m=.5*(a.s[r][h]-c.s[r][h]);
                out[id++]+=q==0?a.s[r][h]*a.v[l][j]:
                    q==1?a.s[r][h]*a.odd[l][j]:
                    q==2?m*a.odd[l][j]:(j?a.same[r][h][j-1]:a.s[r][h]*a.odd[r][0]);
            }
            for(int q=0;q<5;q++)for(int j=0;j<4;j++)for(int k=0;k<4;k++){
                double u=.5*(a.s[r][j]-c.s[r][j]),v=.5*(a.s[l][k]-c.s[l][k]);
                out[id++]+=q==0?a.s[r][j]*a.s[l][k]:
                      q==1?u*v:q==2?u*.5*(a.s[r][k]-c.s[r][k]):
                      q==3?a.s[r][j]*a.s[r][k]:dot(a.a[j],a.a[k]);
            }
            for(int j=0;j<4;j++){
                out[id++]+=a.s[r][j];
                out[id++]+=a.core[j];
            }
            if(id!=nout) std::abort();
        }
    }
    for(auto& v:out)v/=2*count;
    return out;
}
}
