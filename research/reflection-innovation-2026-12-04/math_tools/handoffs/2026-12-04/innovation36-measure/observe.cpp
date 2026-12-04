// Same outer field and exact field fingerprint as paired-prefix.
#include "frozen-words.hpp"
#include "../paired-prefix/field.hpp"

using Word = std::array<double,3>;
using Layers = std::array<std::array<Word,6>,3>;
using Row = std::array<double,27>;

void gram(Row& row,int offset,const Word& a,const Word& b,double scale) {
    int j=offset;
    for(int u=0;u<3;++u)
        for(int v=u;v<3;++v)
            row[j++]+=scale*(a[u]*b[v]+a[v]*b[u])/2;
}

Row measure(const Geometry& g,const Field& f) {
    const int l=g.l;
    const double weight=1./(3*nt*l);
    std::array<std::array<Word,3>,nt> total{};
    Row row{};
    for(int t=0;t<nt;++t) {
        Layers pla{},rect_short{},rect_long{};
        // For each oriented loop (short i, long j), accumulate into the layers
        // normal to each of the three axes. Difference signs are applied below.
        std::array<std::array<Word,6>,3> planar{};
        auto link=[&](int x,int dir)->const Q& {return f[4*(t*g.v+x)+dir+1];};
        for(int x=0;x<g.v;++x) {
            const std::array<int,3> coord={x%l,x/l%l,x/(l*l)};
            for(int k=0;k<3;++k) {
                const int i=(k+1)%3,j=(k+2)%3;
                const int up=g.right[x][k],high=g.right[up][k];
                const Q left=mul(link(x,k),link(up,k));
                for(int sign=0;sign<2;++sign) {
                    const int h=sign?j:i,missing=sign?i:j;
                    const int side=g.right[x][h],diag=g.right[side][k];
                    const Q low=mul(link(x,h),link(side,k));
                    const double b=dot(low,mul(link(x,k),link(up,h)))/l;
                    const double r=dot(mul(low,link(diag,k)),mul(left,link(high,h)))/l;
                    const double s=sign?-1.:1.;
                    pla[k][coord[k]][0]+=s*b;
                    rect_long[k][coord[k]][0]+=s*r;
                    // In the plane normal to h, long k is positive for k=h+1.
                    rect_short[h][coord[h]][0]+=((h+1)%3==k?1.:-1.)*r;
                    // Within the plane normal to 'missing', long first axis is positive.
                    planar[missing][coord[missing]][0]+=((missing+1)%3==k?1.:-1.)*r;
                }
            }
        }
        const auto pinned=spatial_words(g,f,t);
        for(int k=0;k<3;++k) {
            const int r=(k+1)%3;
            std::array<Word,6> w{};
            double old_r=0;
            for(int z=0;z<l;++z) {
                const double m=pla[k][z][0];
                const double p=(planar[k][z][0]+planar[k][(z+1)%l][0])/2;
                w[z]={m,rect_short[k][z][0]-p-(17./16)*m,p};
                old_r+=rect_long[k][z][0]/std::sqrt(l);
                for(int q=0;q<3;++q)total[t][k][q]+=w[z][q]/std::sqrt(l);
            }
            const double u=pinned.rectangle[0]+pinned.rectangle[1]+pinned.rectangle[2];
            const double target=pinned.rectangle[r]-u-(17./16)*pinned.magnetic[r];
            if(std::abs(old_r-pinned.rectangle[r])>2e-12 ||
               std::abs(total[t][k][0]-pinned.magnetic[r])>2e-12 ||
               std::abs(total[t][k][1]-target)>4e-12)
                throw std::logic_error("cyclic rectangle or layer normalization");
            for(int z=0;z<l;++z) {
                const int far=(z+l/2)%l;
                gram(row,0,w[z],w[z],weight);
                gram(row,6,w[z],w[far],weight);
                const double p=planar[k][z][0];
                row[12]+=weight*p*p;
                row[13]+=weight*p*planar[k][far][0];
            }
        }
    }
    for(int lag=0;lag<=2;++lag)
        for(int t=0;t<nt;++t)
            for(int k=0;k<3;++k)
                for(int j=0;j<3;++j)
                    row[14+3*lag+j]+=total[t][k][j]*
                        (total[(t+lag)%nt][k][0]+total[(nt+t-lag)%nt][k][0])/(6*nt);
    const auto id=paired::field_id(f);
    row[23]=id[0];row[24]=id[1];
    for(int t=0;t<nt;++t)for(int k=0;k<3;++k) {
        const double a=total[t][k][0], b=total[t][k][1];
        row[25]+=a*a/(3*nt);row[26]+=a*b/(3*nt);
    }
    return row;
}

int main(int argc,char**argv) {
    if(argc!=4)return 2;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    if(!paired::admit(l,id,frames))return 2;
    Geometry g(l);
    Lattice box(l,nt,true);
    Random rng(paired::outer_seed+paired::stream_offset(l,id));
    Field f=box.initialize(rng,id%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i) {
        for(int j=0;j<5;++j)box.sweep(f,beta,rng);
        const auto row=measure(g,f);
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
