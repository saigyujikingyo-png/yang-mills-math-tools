#define RECT_OBSERVER_LIBRARY
#include "observer.cpp"
int main() {
    double r1,r2,r3,c;
    while(std::cin>>r1>>r2>>r3>>c) {
        const double s=std::sqrt(std::max(0.,1-c*c));
        std::array<Q,4> links{Q{c,s,0,0},identity,identity,identity};
        const auto& k=links[0];
        const Q rev=inverse(k);
        // Actual three-link detours of the four fixed links before removing the tile.
        std::array<Q,4> st{identity,rev,k,k};
        st[1][0]+=r1/beta;st[2][0]+=r2/beta;st[3][0]+=r3/beta;
        const auto v=rect::tile(links,st).integrated[0];
        std::cout<<std::setprecision(17)<<v[0]<<' '<<v[1]<<' '<<v[2]<<' '<<v[3]<<'\n';
    }
    return 0;
}
