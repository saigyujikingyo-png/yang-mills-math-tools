// Frozen finite-circle observables; all measurements leave the Wilson chain untouched.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "../../../../scalar/mixed_paired_free_arc_boundary.cpp"
#include "../paired-prefix/field.hpp"
#include <cassert>

namespace {
constexpr int nt=288, degree=22;
constexpr double beta=2.299188;
using Modes=std::array<double,degree+3>;
using Row=std::array<double,53>;
using Four=std::array<double,4>;

Modes ratios(double r) {
    Modes v{};
    double ratio=0;
    for(int j=56;j>=1;--j) {
        ratio=r/(2*(j+1)+r*ratio);
        if(j<=degree+2)v[j]=ratio;
    }
    v[0]=1;
    for(int j=2;j<=degree+2;++j)v[j]*=v[j-1];
    return v;
}
const Modes centre=[]() {
    Modes w=ratios(beta);
    for(int j=1;j<=degree+2;++j)w[j]*=(j+1);
    return w;
}();
std::array<double,2> moments(double cosine,const std::array<Modes,4>& c) {
    double prev=0,u=1,den=0,one=0,two=0;
    for(int j=0;j<=degree;++j) {
        const double coef=u*(c[0][j]*c[1][j])*(c[2][j]*c[3][j]);
        den+=coef*centre[j];
        one+=coef*(centre[j+1]+(j?centre[j-1]:0))/2;
        two+=coef*(centre[j+2]+(j?2:1)*centre[j]+(j>=2?centre[j-2]:0))/4;
        const double next=2*cosine*u-prev;
        prev=u;u=next;
    }
    assert(den>.009 && two/den+1e-12>=one*one/(den*den) && two/den<1+1e-12);
    return {one/den,two/den};
}
std::array<double,2> heat_face(const std::array<Q,4>& link,const std::array<Q,4>& staple) {
    const Q ab=mul(link[0],link[1]), dc=mul(link[3],link[2]);
    const std::array<Q,4> detour{mul(dc,inverse(link[1])),mul(inverse(link[0]),dc),
                                 mul(inverse(link[3]),ab),mul(ab,inverse(link[2]))};
    std::array<Q,4> pole{};
    std::array<Modes,4> c;
    for(int e=0;e<4;++e) {
        for(int i=0;i<4;++i)pole[e][i]=staple[e][i]-detour[e][i];
        const double r=std::sqrt(dot(pole[e],pole[e]));
        c[e]=ratios(beta*r);
        if(r>0)for(double& v:pole[e])v/=r;
        else pole[e]=identity;
    }
    return moments(dot(mul(pole[0],pole[1]),mul(pole[3],pole[2])),c);
}
struct Layer { double m=0,mi=0,q=0,qi=0,rect=0,flat=0,upper=0,lower=0; };
struct Site { double tangent=0, shear=0; };

Row observe(int l,const boundary::Lattice& lat,const boundary::Field& field,int offset) {
    const int volume=l*l*l;
    const std::array<int,3> stride{1,l,l*l};
    std::vector<std::array<int,3>> right(volume);
    for(int i=0;i<volume;++i)for(int d=0;d<3;++d)
        right[i][d]=i+(i/stride[d]%l==l-1?1-l:1)*stride[d];
    auto index=[&](int t,int n,int z){return (t*3+n)*l+z;};
    std::vector<Layer> layers(nt*3*l);
    std::vector<std::array<double,3>> raw(nt),sm(nt);
    for(int t=0;t<nt;++t) {
        std::vector<std::array<Q,3>> staples(volume);
        std::vector<std::array<Site,3>> sites(volume);
        for(int x=0;x<volume;++x)for(int d=0;d<3;++d)
            staples[x][d]=lat.edge_staple(field,4*(t*volume+x)+1+d);
        auto link=[&](int x,int d)->const Q&{return field[4*(t*volume+x)+1+d];};
        for(int x=0;x<volume;++x) {
            double face[3][3]{},first[3][3]{},second[3][3]{},rect[3][3]{};
            for(int d=0;d<3;++d)for(int e=0;e<3;++e)if(d!=e) {
                const int xd=right[x][d],xe=right[x][e];
                if(d<e) {
                    face[d][e]=face[e][d]=dot(mul(link(x,d),link(xd,e)),mul(link(x,e),link(xe,d)));
                    const auto mean=heat_face({link(x,d),link(xd,e),link(xe,d),link(x,e)},
                                              {staples[x][d],staples[xd][e],staples[xe][d],staples[x][e]});
                    first[d][e]=first[e][d]=mean[0];
                    second[d][e]=second[e][d]=mean[1];
                }
                rect[d][e]=dot(mul(mul(link(x,d),link(xd,d)),link(right[xd][d],e)),
                               mul(mul(link(x,e),link(xe,d)),link(right[xe][d],d)));
            }
            for(int n=0;n<3;++n) {
                const int a=(n+1)%3,b=(n+2)%3;
                const double u=face[a][n],v=face[b][n],dm=u-v,di=first[a][n]-first[b][n];
                sites[x][n]={face[a][b],dm};
                auto& s=layers[index(t,n,x/stride[n]%l)];
                s.m+=dm/l;s.mi+=di/l;
                s.q+=(u*u-v*v-1.2*dm)/l;
                s.qi+=(second[a][n]-second[b][n]-1.2*di)/l;
                s.rect+=(rect[a][n]-rect[b][n])/l;
                s.flat+=(rect[a][b]-rect[b][a])/l;
                raw[t][n]+=dm;sm[t][n]+=di;
            }
        }
        for(int x=0;x<volume;++x)for(int n=0;n<3;++n) {
            const auto& s=sites[x][n];
            auto& lay=layers[index(t,n,x/stride[n]%l)];
            lay.upper+=(sites[right[x][n]][n].tangent-.6)*s.shear/l;
            lay.lower+=(s.tangent-.6)*s.shear/l;
        }
        for(int n=0;n<3;++n) {raw[t][n]/=std::sqrt(volume);sm[t][n]/=std::sqrt(volume);}
    }
    Row out{};
    for(int t=0;t<nt;++t) for(int n=0;n<3;++n) for(int z0=0;z0<l;++z0) {
        const int z=(z0+1)%l, mir=(z0+l-2)%l;
        auto reader=[&](int i,bool reflected) {
            const auto& s=layers[index(t,n,i)];
            return Four{s.m,s.rect-(s.flat+layers[index(t,n,(i+1)%l)].flat)/2-23.*s.m/16,
                        s.q,reflected?s.lower:s.upper};
        };
        const auto g=reader(z,false),mirror=reader(mir,true);
        const auto& s=layers[index(t,n,z)];
        for(int i=0;i<4;++i)for(int j=1;j<=3;++j) {
            const double bare=(raw[(t+nt-j)%nt][n]+raw[(t+j)%nt][n])/2;
            const double smooth=(sm[(t+nt-j)%nt][n]+sm[(t+j)%nt][n])/2;
            double value=g[i]*smooth;
            if(i==0||i==2) {
                const double ig=i==0?s.mi:s.qi;
                value=j==1?(g[i]*smooth+ig*bare)/2:ig*smooth;
            }
            out[3*i+j-1]+=value;
            out[38+3*i+j-1]+=g[i]*bare;
        }
        int k=12;
        for(int i=0;i<4;++i)for(int j=i;j<4;++j)out[k++]+=g[i]*g[j];
        for(int i=0;i<4;++i)for(int j=i;j<4;++j)out[k++]+=(g[i]*mirror[j]+g[j]*mirror[i])/2;
        for(int i=1;i<=3;++i)for(int j=i;j<=3;++j)
            out[k++]+=(sm[(t+nt-i)%nt][n]*sm[(t+j)%nt][n]+sm[(t+nt-j)%nt][n]*sm[(t+i)%nt][n])/2;
    }
    for(auto& v:out)v/=3.*nt*l;
    const auto id=paired::field_id(field);
    out[50]=id[0];out[51]=id[1];
    for(int t=0;t<nt;++t)for(int n=0;n<3;++n) {
        const int u=(t+3)%nt;
        out[52]+=(t%4==offset?raw:sm)[t][n]*(u%4==offset?raw:sm)[u][n]/(3*nt);
    }
    return out;
}
}
int main(int argc,char** argv) {
    if(argc==2 && std::string(argv[1])=="moments") {
        std::cout.precision(17);
        for(int i=0;i<19;++i) {
            std::array<Modes,4> c;
            for(int e=0;e<4;++e)c[e]=ratios(beta*(i*(e+1)%19)*5/18);
            const auto m=moments((i-9)/9.,c);
            std::cout<<i<<" "<<m[0]<<" "<<m[1]<<"\n";
        }
        return 0;
    }
    if(argc!=5)return 2;
    const int l=std::stoi(argv[1]),i=std::stoi(argv[2]),count=std::stoi(argv[3]);
    const std::string mode=argv[4];
    const bool old=mode=="anchor";
    if((!old && mode!="new")||(l!=4&&l!=6)||i<0||i>=32||count<1||count>24)return 2;
    boundary::Lattice lat(l,nt,true);
    Random rng((old?681924130527841ULL:538126470914337ULL)+paired::stream_offset(l,i));
    auto field=lat.initialize(rng,i%2);
    for(int k=0;k<320;++k)lat.sweep(field,beta,rng);
    for(int frame=0;frame<count;++frame) {
        for(int k=0;k<5;++k)lat.sweep(field,beta,rng);
        const auto row=observe(l,lat,field,(frame+i)%4);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
