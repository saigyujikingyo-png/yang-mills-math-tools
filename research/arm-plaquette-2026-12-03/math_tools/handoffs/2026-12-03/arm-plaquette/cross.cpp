#define TEST_PLATE
#include "arms.cpp"
int main(){
    // All 6 oriented faces of a 4^3 x 8 test field in (t,z,y,x) storage.
    const int V=4*4*4*8;
    Lattice box(4,8,true);
    Field f(4*V);
    const int N[4]={8,4,4,4},step[4]={64,1,4,16};
    while(std::cin.read(reinterpret_cast<char*>(f.data()),f.size()*sizeof(Q))){
        std::vector<local::Link> tab(f.size());
        for(size_t e=0;e<f.size();e++){
            Q h=box.edge_staple(f,int(e));
            tab[e]={h,local::single(beta*beta*dot(h,h))};
        }
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int a=0;a<V;a++){
            auto go=[&](int k){return a+step[k]*(a/step[k]%N[k]==N[k]-1?1-N[k]:1);};
            auto z=local::read(f,tab,4*a+i,4*go(i)+j,4*a+j,4*go(j)+i);
            local::emit(z);
        }
    }
    return 0;
}
