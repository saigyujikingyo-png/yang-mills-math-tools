#include "frozen-words.hpp"
using Pair=std::array<double,2>;
using ThreeRows=std::array<double,3>;

std::array<double,6> prefix_costs(const Geometry& g,const Field& f,int time){
    const int l=g.l,width=l/2-1;
    // For each polarization, word, and normal extent keep the base-layer sum.
    using Layers=std::array<double,6>;
    using WordLayers=std::array<std::array<Layers,3>,2>;
    std::array<WordLayers,3> layers{};
    const int base=time*g.v;
    auto link=[&](int x,int a)->const Q&{return f[4*(base+x)+a+1];};
    for(int x=0;x<g.v;++x){
        int coord[3]={x%l,(x/l)%l,x/(l*l)};
        for(int r=0;r<3;++r){
            int k=(r+2)%3,z=g.right[x][k],zz=g.right[z][k];
            Q left=mul(link(x,k),link(z,k));
            for(int a=0;a<2;++a){
                int i=(r+a)%3,xi=g.right[x][i],xiz=g.right[xi][k];
                double sign=a?-1:1;
                Q edge=mul(link(x,i),link(xi,k));
                double m=sign*dot(edge,mul(link(x,k),link(z,i)))/g.root;
                double rr=sign*dot(mul(edge,link(xiz,k)),mul(left,link(zz,i)))/g.root;
                layers[r][0][1][coord[k]]+=m;
                for(int p=0;p<3;++p){
                    int n=(p+2)%3,w=n==k?2:n==i?1:0;
                    layers[p][1][w][coord[n]]+=((p==r?2.:-1.)/3)*rr;
                }
            }
        }
    }
    std::array<double,6> out{};
    for(const auto& pol:layers){
        for(int c=0;c<l;++c){
            Pair plus{},minus{};
            for(int k=0;k<2;++k)for(int w=0;w<=2;++w)for(int z=0;z<width;++z){
                plus[k]+=(double(l)/width)*pol[k][w][(c+z)%l];
                minus[k]+=(double(l)/width)*pol[k][w][(c-z-w+l)%l];
            }
            int h=0;
            for(int i=0;i<2;++i)for(int j=i;j<2;++j){
                out[h]+=(plus[i]*plus[j]+minus[i]*minus[j])/(6*l);
                out[3+h]+=(plus[i]*minus[j]+minus[i]*plus[j])/(6*l);
                ++h;
            }
        }
    }
    return out;
}
int main(int argc,char** argv){
    if(argc!=4)return 2;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),nframe=std::stoi(argv[3]);
    if((l!=4&&l!=6)||id<0||id>=48||nframe<1||nframe>48)return 3;
    Geometry g(l);Lattice box(l,nt,true);
    Random rng(198175460220791ULL+1000000007ULL*l+1000003ULL*id);
    Field f=box.initialize(rng,id%2);
    for(int j=0;j<320;++j)box.sweep(f,beta,rng);
    for(int a=0;a<nframe;++a){
        for(int j=0;j<5;++j)box.sweep(f,beta,rng);
        std::array<double,9> row{};
        for(int t=0;t<nt;++t){
            auto c=prefix_costs(g,f,t);
            for(int k=0;k<6;++k)row[k]+=c[k]/nt;
            const auto w=spatial_words(g,f,t);
            const double mean=(w.rectangle[0]+w.rectangle[1]+w.rectangle[2])/3;
            for(int p=0;p<3;++p){
                double m=w.magnetic[p],r=w.rectangle[p]-mean;
                row[6]+=m*m/(3*nt);row[7]+=m*r/(3*nt);row[8]+=r*r/(3*nt);
            }
        }
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:4;
}
