#define WINDING_READER_LIBRARY
#include "observe.cpp"

int main(){
    for(int side:{4,6}){
        Geometry g(side);Lattice box(side,nt,true);
        Field f(4*nt*g.volume,identity);
        const double angle=std::acos(-1.)/(2*side);
        for(int x=0;x<g.volume;++x)if(g.coord(x,2)==1||g.coord(x,2)==2)
            f[4*x+1]={std::cos(angle),std::sin(angle),0.,0.};
        auto read_near=[&](){
            Planes raw{},mean{};
            planes(g,box,f,0,false,raw,mean);
            return words(raw,side,2,0,1);
        };
        auto verify=[&](const Four& row){
            const Four expected={0.,0.,-double(side),0.};
            for(int i=0;i<4;++i)if(std::abs(row[i]-expected[i])>2e-12)
                throw std::logic_error("flat near-layer holonomy, raw M/B/Q/h mismatch");
        };
        verify(read_near());
        // Change every complement link. The entire near J, including old outgoing
        // links, stays fixed; the far wall is unused by all four bare readers.
        Random rng(637821054912871ULL+side);
        for(int t=0;t<nt;++t)for(int x=0;x<g.volume;++x)for(int a=0;a<4;++a)
            if((t!=0&&t!=nt/2)||a==0||g.coord(x,2)>2)
                f[4*(t*g.volume+x)+a]=rng.haar();
        verify(read_near());
        // Independently gauge-transform the near spatial links.
        std::vector<Q> gauge(g.volume);
        for(auto& u:gauge)u=rng.haar();
        for(int x=0;x<g.volume;++x)for(int a=0;a<3;++a){
            auto& u=f[4*x+a+1];
            u=mul(mul(gauge[x],u),inverse(gauge[g.next[x][a]]));
        }
        verify(read_near());
    }
    return 0;
}
