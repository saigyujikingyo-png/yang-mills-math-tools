// Local summand costs, with no spatial average inside either factor.
#define LOCAL42_READER_LIBRARY
#include "observe.cpp"

namespace {
using Table=std::array<double,3>;
using PointRow=std::array<double,42>;
struct FaceRow {double p=0;Table rect{};};
using Site=std::array<FaceRow,3>; // missing normal labels the two face axes

PointRow costs(const Geometry& g,const Field& f) {
    const int l=g.l,v=g.volume;
    PointRow out{};
    std::vector<Site> faces(v);
    std::vector<std::array<Four,3>> cells(v);
    auto shift=[&](int x,int n,int d){
        return x+g.stride[n]*(wrap(g.coord(x,n)+d,l)-g.coord(x,n));
    };
    for(int t=0;t<nt;++t){
        auto link=[&](int x,int a)->const Q& {return f[4*(t*v+x)+a+1];};
        for(int x=0;x<v;++x)for(int a=0;a<3;++a)for(int b=a+1;b<3;++b) {
            const int xa=g.next[x][a],xb=g.next[x][b];
            const Q ab=mul(link(x,a),link(xa,b)),ba=mul(link(x,b),link(xb,a));
            auto& q=faces[x][3-a-b];
            q.p=dot(ab,ba);
            auto rectangle=[&](int d,int e){
                const int xd=g.next[x][d],xe=g.next[x][e];
                const Q bot=mul(mul(link(x,d),link(xd,d)),link(g.next[xd][d],e));
                const Q top=mul(mul(link(x,e),link(xe,d)),link(g.next[xe][d],d));
                return dot(bot,top);
            };
            q.rect[a]=rectangle(a,b);
            q.rect[b]=rectangle(b,a);
        }
        auto flat=[&](int x,int n){
            const auto& p=faces[x][n].rect;
            return p[(n+1)%3]-p[(n+2)%3];
        };
        for(int x=0;x<v;++x)for(int n=0;n<3;++n){
            const int a=(n+1)%3,b=(n+2)%3;
            const auto& pa=faces[x][b];
            const auto& pb=faces[x][a];
            const double qa=faces[g.next[x][b]][b].p,qb=faces[g.next[x][a]][a].p;
            const double m=(pa.p+qa-pb.p-qb)/2;
            const double rect=pa.rect[a]-pb.rect[b]-(flat(x,n)+flat(g.next[x][n],n))/2-17*m/16;
            cells[x][n]={m,rect,pa.p*qa-pb.p*qb,flat(x,n)};
        }
        for(int n=0;n<3;++n) {
            std::vector<Four> plane(l),mirror(l);
            for(int x=0;x<v;++x) {
                Four pos=cells[g.next[x][n]][n],neg=cells[shift(x,n,-2)][n];
                pos[3]=neg[3]=cells[x][n][3];
                for(int i=0;i<4;++i){
                    plane[g.coord(x,n)][i]+=pos[i]/l;
                    mirror[g.coord(x,n)][i]+=neg[i]/l;
                }
                const double norm=1./(2*nt*3*v);
                int k=0;
                for(int i=0;i<4;++i)for(int j=i;j<4;++j) {
                    out[k]+=norm*(pos[i]*pos[j]+neg[i]*neg[j]);
                    out[10+k++]+=norm*(pos[i]*neg[j]+neg[i]*pos[j]);
                }
                const double gp=pos[2]-1.2*pos[0],gm=neg[2]-1.2*neg[0];
                out[20]+=norm*(gp*gp+gm*gm);
                out[21]+=2*norm*gp*gm;
            }
            // Independent route back to the pre-existing plane W,H frame checks.
            for(int z=0;z<l;++z) {
                const auto& a=plane[z];const auto& b=mirror[z];
                const double norm=1./(2*nt*3*l);
                int k=0;
                for(int i=0;i<4;++i)for(int j=i;j<4;++j){
                    out[22+k]+=norm*(a[i]*a[j]+b[i]*b[j]);
                    out[32+k++]+=norm*(a[i]*b[j]+b[i]*a[j]);
                }
            }
        }
    }
    return out;
}
}

int main(int argc,char** argv){
    if(argc!=2)return 2;
    Geometry g(6);Field f(4*nt*g.volume);
    const auto bytes=static_cast<std::streamsize>(sizeof(Q)*f.size());
    for(int fr=0;fr<std::stoi(argv[1]);++fr){
        std::cin.read(reinterpret_cast<char*>(f.data()),bytes);
        if(std::cin.gcount()!=bytes)return 3;
        const auto row=costs(g,f);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cin.peek()==std::char_traits<char>::eof()&&std::cout.good()?0:4;
}
