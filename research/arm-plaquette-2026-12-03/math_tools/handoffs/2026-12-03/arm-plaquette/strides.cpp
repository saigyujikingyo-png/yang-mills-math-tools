// Apply the four-link reading after bounded parallel time moves.
// Same auxiliary stream convention as cut-arm-average, no changes to the outer chain.
#define TEST_PLATE
#include "arms.cpp"
int main(int argc,char**argv){
    if(argc!=4)return 2;
    int L=std::stoi(argv[1]),id=std::stoi(argv[2]),n=std::stoi(argv[3]);
    if((L!=4&&L!=6)||id<0||id>31||n<1||n>96)return 3;
    Geometry g(L);Lattice box(L,nt,true);
    Random rng(95383511820843ULL+1000000007ULL*L+1000003ULL*id);
    Field x=box.initialize(rng,id%2);
    for(int i=0;i<320;i++)box.sweep(x,beta,rng);
    for(int a=0;a<n;a++){
        for(int i=0;i<5;i++)box.sweep(x,beta,rng);
        Field y=x;
        Random inner(738572402691803ULL+1000000007ULL*L+1000003ULL*id+1009ULL*a);
        for(int j=1;j<=8;j++){
            for(int t=(j+a+id)%2;t<nt;t+=2){
                for(int m=t*g.v;m<(t+1)*g.v;m++)
                    for(int k=1;k<=3;k++)box.update_edge(y,4*m+k,beta,inner);
            }
            if(j%2)for(int m=0;m<nt*g.v;m++)box.update_edge(y,4*m,beta,inner);
            if(j==4||j==8){
                auto f=local::observe(g,box,y);
                for(auto& t:f)for(auto& r:t){local::emit(r[2]);local::emit(r[5]);}
            }
        }
    }
}
