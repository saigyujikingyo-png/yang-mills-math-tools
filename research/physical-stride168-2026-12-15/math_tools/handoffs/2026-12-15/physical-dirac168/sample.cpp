#include "wilson.hpp"
int main() {
    Geometry small(6),large(8);
    #pragma omp parallel for schedule(dynamic,1)
    for(int j=0;j<4*chains;++j){
        int box=j%4, id=j/4;
        auto& g=box<2?small:large;
        Random r(1681222321ULL+box*1000003ULL+id*1009ULL);
        Field u(g.M);
        for(auto& q:u)q=id%2?r.haar():Q{1,0,0,0};
        std::ofstream out(filename(box,id),std::ios::binary);
        out.exceptions(std::ios::failbit | std::ios::badbit);
        for(int i=0;i<warm+thin*counts;++i){
            g.sweep(u,r,betas[box%2]);
            if(i>=warm && (i-warm+1)%thin==0)
                out.write(reinterpret_cast<const char*>(u.data()),g.M*sizeof(Q));
        }
        out.close();
    }
}
