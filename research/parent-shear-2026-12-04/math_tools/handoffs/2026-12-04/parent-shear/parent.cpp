// Local reflection-odd responses and the unshifted mother on the same time circle.
#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"
#include "../paired-prefix/field.hpp"

namespace parent {
using namespace prefix34;
constexpr double correction = 1.0/32;
using Row = std::array<double,34>;

Row measure(const Geometry& geom,const Lattice& box,const Field& field) {
    LocalReads read(geom,box,field);
    Row row{};
    for(int t=0;t<nt;++t)for(int x=0;x<geom.v;++x) {
        const int back=(x+geom.v-geom.l*geom.l)%geom.v;
        const auto pos=[&](int time,int site){return wrap(t+time,nt)*geom.v+site;};
        const int root=pos(0,x),side=pos(0,geom.right[x][0]);
        const auto b=[&](int lag){return read.four[pos(lag,x)];};
        const auto odd=[&](int lag){return b(lag)-read.four[pos(lag,back)];};
        const auto rawb=[&](int lag){return read.raw[pos(lag,x)];};
        const auto rawodd=[&](int lag){return rawb(lag)-read.raw[pos(lag,back)];};
        double p=(odd(1)+odd(-1))/2, q=(odd(2)+odd(-2))/2;
        row[0]+=read.raw[root]*read.raw[root];
        row[1]+=read.raw[root]*read.raw[side];
        row[2]+=read.raw[root]*p; row[3]+=read.four[root]*q;
        row[4]+=read.raw[side]*p; row[5]+=read.four[side]*q;
        row[6]+=b(-1)*b(1); row[7]+=b(-1)*b(2);
        row[8]+=b(-2)*b(1); row[9]+=b(-2)*b(2);
        row[10]+=odd(-1)*odd(1); row[11]+=odd(-1)*odd(2);
        row[12]+=odd(-2)*odd(1); row[13]+=odd(-2)*odd(2);
        for(int i=1;i<=2;++i)for(int j=1;j<=2;++j){
            const int ij=(i-1)*2+j-1;
            row[14+ij]+=rawb(-i)*rawb(j);
            row[18+ij]+=rawodd(-i)*rawodd(j);
            row[26+ij]+=b(-i)*read.four[pos(j,back)];
        }
        for(int i=0;i<2;++i){
            const double trial=read.raw[i==0?root:side];
            row[22+2*i]+=trial*(rawodd(1)+rawodd(-1))/2;
            row[23+2*i]+=trial*(rawodd(2)+rawodd(-2))/2;
        }
    }
    for(auto& value:row)value/=nt*geom.v;
    row[30]=row[3]-correction*row[2];
    row[31]=row[5]-correction*row[4];
    auto id=paired::field_id(field);
    row[32]=id[0];row[33]=id[1];
    return row;
}
}
int main(int argc,char** argv){
    if(argc!=5)return 2;
    const int side=std::stoi(argv[1]),chain=std::stoi(argv[2]),frames=std::stoi(argv[3]);
    const auto base=std::stoull(argv[4]);
    const bool confirm=base==748364219057639ULL;
    if((side!=4&&side!=6)||(confirm&&side!=4)||chain<0||chain>=(confirm?64:32)
       ||frames<1||frames>(confirm?40:24))return 2;
    Geometry geom(side);Lattice box(side,nt,true);
    Random rng(base+paired::stream_offset(side,chain));
    Field f=box.initialize(rng,chain%2);
    for(int i=0;i<320;++i)box.sweep(f,beta,rng);
    for(int i=0;i<frames;++i){
        for(int s=0;s<5;++s)box.sweep(f,beta,rng);
        local::emit(parent::measure(geom,box,f));
    }
    return std::cout.good()?0:3;
}
