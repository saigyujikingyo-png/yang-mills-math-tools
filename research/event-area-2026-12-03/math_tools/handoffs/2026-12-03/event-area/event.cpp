// Same cut, two arms, identical total source in every comparison.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "../../../../scalar/mixed_paired_free_arc_boundary.cpp"
#include <algorithm>
#include <cmath>
namespace ev {
using boundary::Field;
constexpr int L=6,T=8,V=L*L*L,M=T/2;
constexpr double beta=2.299188;
constexpr int stride[3]={1,L,L*L};
using Slice=std::array<std::array<double,V>,3>;
using Tape=std::array<Slice,T>;
using Row=std::array<double,12>;
int adv(int x,int k,int h){
    int d=stride[k];
    return x+d*((x/d%L+L+h)%L-x/d%L);
}
Slice shear(const Field& f,int t){
    Slice a{},g{};
    for(int x=0;x<V;x++){
        auto face=[&](int i,int j){
            auto e=[&](int y,int k){return f[4*(V*t+y)+1+k];};
            return dot(mul(e(x,i),e(adv(x,i,1),j)),mul(e(x,j),e(adv(x,j,1),i)));
        };
        for(int k=0;k<3;k++)a[k][x]=(face(k,(k+1)%3)-face(k,(k+2)%3))*.5;
    }
    for(int k=0;k<3;k++)for(int x=0;x<V;x++)
        g[k][x]=(a[k][x]-a[k][adv(x,(k+1)%3,1)])*.5;
    return g;
}
Row read(const Tape& g,int offset,int t){
    Row a{};
    for(int b:{offset,offset+M})for(int k=0;k<3;k++){
        auto& u=g[(b+T-t)%T][k];auto& v=g[(b+t)%T][k];
        auto& cut=g[b][k];auto& far=g[(b+M)%T][k];
        for(int x=0;x<V;x++){
            double z=u[x]*v[x];
            for(int h=0;h<=3;h++){
                int y=adv(x,k,h),p=adv(x,k,-h);
                a[h]+=.5*u[x]*(v[y]+v[p]);
                if(h){
                    double w=std::abs(cut[x])>std::abs(cut[y]);
                    a[3+h]+=w*(z-u[y]*v[y]);
                    a[6+h]+=(w-(std::abs(cut[p])>std::abs(cut[x])))*z;
                    if(h==1){
                        double q=std::abs(far[x])>std::abs(far[y]);
                        a[10]+=q*(z-u[y]*v[y]);
                        double xx=cut[x]+far[x],yy=cut[y]+far[y];
                        a[11]+=(std::abs(xx)>std::abs(yy))*(z-u[y]*v[y]);
                    }
                }
            }
        }
    }
    for(double& x:a)x/=(6*V);
    return a;
}
void generate(int i,bool fixture){
    boundary::Lattice lat(L,T,true);
    auto seed=7301327431193ULL+1000003ULL*i;
    Random out(seed),left(seed+500000000003ULL),right(seed+600000000011ULL);
    Field f=lat.initialize(out,i%2);
    int warm=fixture?2:(i%2?768:512),inner=fixture?3:96;
    for(int j=0;j<warm;j++)lat.sweep(f,beta,out);
    for(int j=0;j<(fixture?1:64);j++){
        for(int n=0;n<5;n++)lat.sweep(f,beta,out);
        int offset=(i+j)%M;
        Field w=f;
        auto dump=[&](){if(fixture)std::cout.write(reinterpret_cast<const char*>(w.data()),w.size()*sizeof(Q));};
        dump();
        Tape g{},raw{};
        for(int t=0;t<T;t++){
            raw[t]=shear(f,t); if(t%M==offset)g[t]=raw[t];
        }
        for(int n=0;n<inner;n++){
            for(int t=0;t<T;t++){
                int r=(t+T-offset)%T; Random& branch=r<M?left:right;
                for(int x=t*V;x<(t+1)*V;x++)for(int k=0;k<4;k++)
                    if(!k||r%M)lat.update_edge(w,4*x+k,beta,branch);
            }
            dump();
            for(int t=0;t<T;t++)if(t%M!=offset){
                auto q=shear(w,t);
                for(int k=0;k<3;k++)for(int x=0;x<V;x++)g[t][k][x]+=q[k][x]/inner;
            }
        }
        for(auto tape:{&raw,&g})for(int t:{1,2}){
            auto v=read(*tape,offset,t);
            std::cout.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(double));
        }
    }
}
}
int main(int argc,char** argv){
    if(argc!=3)return 1;
    ev::generate(std::stoi(argv[1]),std::stoi(argv[2])!=0);
}
