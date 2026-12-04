// Independent path traversal and Bessel means for all four sheet color classes.
#define TRANSLATED_LIBRARY
#include "observe.cpp"
#include <iomanip>

namespace {
using namespace translated;
double walk(const Geometry& g,const Field& field,int t,int origin,
            std::initializer_list<int> steps){
    int x=origin;
    Q value{1.,0.,0.,0.};
    for(int step:steps){
        const int axis=std::abs(step)-1;
        if(step<0)for(int n=1;n<g.l;++n)x=g.right[x][axis];
        const Q edge=field[spatial_edge(g,t,x,axis)];
        value=mul(value,step>0?edge:inverse(edge));
        if(step>0)x=g.right[x][axis];
    }
    if(x!=origin)throw std::logic_error("fixture walk did not close");
    return value[0];
}
Word explicit_words(const Geometry& g,const Field& f,int t,int z){
    Word result{};
    for(int x=z*g.l*g.l;x<(z+1)*g.l*g.l;++x){
        const auto square=[&](int y){return walk(g,f,t,y,{1,2,-1,-2});};
        const int xx=g.right[g.right[x][0]][0],yy=g.right[g.right[x][1]][1];
        result[0]+=(walk(g,f,t,x,{1,1,2,-1,-1,-2})-walk(g,f,t,x,{1,2,2,-1,-2,-2}))/g.l;
        result[1]+=square(x)*(square(xx)-square(yy))/g.l;
    }
    return result;
}
}
int main(){
    using namespace translated;
    plane34::test_color();
    int checks=0;
    double largest=0;
    for(int side:{4,6}){
        Geometry g(side);Lattice box(side,nt,true);Random rng(73178975+side);
        Field f=box.initialize(rng,true);
        for(int z=0;z<side;++z){
            const int t=7+z;
            auto base=terms(g,f,t,z),standalone=explicit_words(g,f,t,z),projected=color_terms(g,box,f,t,z);
            Word summed{};
            for(int axis=0;axis<2;++axis)for(int parity=0;parity<2;++parity){
                Field substituted=f;
                for(int xy=0;xy<side*side;++xy){
                    const int transverse=axis==0?xy/side:xy%side;
                    if(transverse%2!=parity)continue;
                    const int edge=spatial_edge(g,t,z*side*side+xy,axis);
                    const Q q=box.edge_staple(f,edge);
                    const double length=std::sqrt(dot(q,q));
                    const double scale=length==0?beta/4:std::cyl_bessel_i(2.,beta*length)/
                                      (length*std::cyl_bessel_i(1.,beta*length));
                    for(int k=0;k<4;++k)substituted[edge][k]=scale*q[k];
                }
                const auto x=explicit_words(g,substituted,t,z);
                for(int k=0;k<2;++k)summed[k]+=x[k]/4;
            }
            for(int k=0;k<2;++k){
                largest=std::max({largest,std::abs(summed[k]-projected[k]),std::abs(base[k]-standalone[k])});
                checks+=2;
            }
        }
    }
    if(largest>2e-13)throw std::runtime_error("independent sheet integrals differ");
    std::cout<<std::setprecision(16)<<"{\"checks\":"<<checks<<",\"max_error\":"<<largest<<"}\n";
}
