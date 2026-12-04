// Recompute the four-step failed square with a full parent copy per independent arm.
#define LOCAL_ENDPOINT_NO_MAIN
#include "observe.cpp"

int main(int argc,char**argv) {
    using namespace local_endpoint;
    static_assert(L==4 && h==4 && centers==6);
    if(argc!=3) return 2;
    const int ch=std::stoi(argv[1]);
    const U64 old_inner=731920486510637ULL+paired::stream_offset(L,ch);
    const U64 new_inner=std::stoull(argv[2])+paired::stream_offset(L,ch);
    Random outer(390714863925017ULL+paired::stream_offset(L,ch));
    Lattice box(L,N,true);
    auto field=box.initialize(outer,ch%2);
    for(int j=0;j<400;++j) box.sweep(field,beta,outer);
    for(int k=0;k<16;++k) {
        for(int j=0;j<6;++j) box.sweep(field,beta,outer);
        const auto id=paired::field_id(field);
        std::array<double,3+centers*10> row{};
        row[0]=id[0]; row[1]=id[1];
        for(int j=0;j<centers;++j) {
            const int t=(ch+k)%spacing+spacing*j;
            Cut cut((ch+k+j)%3,(ch+2*k+j)%L);
            for(int i=0;i<10;++i) {
                U64 key=i<2 ? mix(old_inner+10000ULL*k+2*j+i) :
                              mix(new_inner+10000ULL*k+32*j+i);
                std::array<double,2> sums{};
                for(int side=0;side<2;++side) {
                    const int sign=side==0?1:-1;
                    auto fresh=field;
                    sample(box,fresh,field,t+(sign==1?0:-4*h),4*h,cut,-1,mix(key+side),[&](){
                        sums[side]+=arm(fresh,t,sign,cut)[sites]/3;
                    });
                }
                row[3+10*j+i]=(sums[0]-sums[1])/2;
            }
            row[2]+=row[3+10*j]*row[4+10*j]*(1./centers);
        }
        std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    }
    return std::cout.good()?0:3;
}
