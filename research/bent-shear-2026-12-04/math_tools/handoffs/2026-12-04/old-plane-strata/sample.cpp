// The old-wall sweep and three-word endpoint integrals are included unchanged.
#include "magnetic-lib.hpp"

namespace strata {
using namespace magnetic37;
constexpr int cut_count = 16, branches = 4, columns = 30;
constexpr U64 outer_base_seed = 904735618270543ULL, branch_base_seed = 730618293507147ULL;
using Record = std::array<double, columns>;
using Two = std::array<double, 2>;

double old_trace(const Geometry& geo, const Field& field, int t, int old) {
    auto edge = [&](int x, int d) -> const Q& {return field[4*(t*vol+x)+d+1];};
    double total = 0;
    for (int i = 0; i < area; ++i) {
        const int x = old*area + i;
        for (const Q* value : {&edge(x,0),&edge(geo.right[x][0],1),
                              &edge(x,1),&edge(geo.right[x][1],0)})
            for (double component : *value) if (!(std::abs(component)<=2))
                throw std::logic_error("old plaquette link outside audited bounds");
        total += dot(mul(edge(x,0), edge(geo.right[x][0],1)),
                     mul(edge(x,1), edge(geo.right[x][1],0)));
    }
    return total / area;
}

Two volume_magnet(const Geometry& geo, const Lattice& box, const Field& field, int t) {
    std::array<std::array<Q,3>,vol> staples;
    auto link = [t](int x, int d) {return 4*(t*vol+x) + d + 1;};
    for (int x = 0; x < vol; ++x) for (int d = 0; d < 3; ++d)
        staples[x][d] = box.edge_staple(field,link(x,d));
    Two total{};
    for (int x = 0; x < vol; ++x) for (int d : {0,1}) {
        const int xd = geo.right[x][d], xz = geo.right[x][2];
        const auto face = rect::tile(
            {field[link(x,d)], field[link(xd,2)], field[link(xz,d)], field[link(x,2)]},
            {staples[x][d], staples[xd][2], staples[xz][d], staples[x][2]});
        const int sign = d == 0 ? 1 : -1;
        total[0] += sign*face.face;
        total[1] += sign*face.face4;
    }
    for (double& z : total) z /= geo.root;
    return total;
}

Record measure(const Geometry& geo, const Lattice& box, const Lattice& slab,
               const Field& field, const Two& fingerprint, int chain, int frame, int k) {
    const int t = (chain+frame)%18+18*k, old = (chain+2*frame+k)%l;
    Record out{};
    out[0]=t; out[1]=old; out[2]=old_trace(geo,field,t,old);
    const Plane p(old);
    const Field start = restrict_time(field,t);
    const auto center = three_words(geo,slab,start,half,p);
    const Word raw = whole(center.raw), integral = whole(center.integral);
    out[3]=raw[2]; out[4]=raw[1]; out[5]=integral[2]; out[6]=integral[1];
    for (int s=0; s<2; ++s) for (int j=1; j<=3; ++j) {
        const auto z = volume_magnet(geo,box,field,mod(t+(s?j:-j),nt));
        const int n = 7+6*s+2*(j-1);
        out[n]=z[0]; out[n+1]=z[1];
    }
    const auto edges = active_edges(old);
    for (int arm=0; arm<branches; ++arm) {
        const U64 index = ((24ULL*chain+frame)*cut_count+k)*branches+arm;
        Random rng(mix(branch_base_seed+1000000007ULL*l+index));
        Field u=start;
        for (int step=1; step<=22; ++step) {
            update(slab,u,edges,rng);
            if (step < 8 || step%2 != 0) continue;
            const Word r=whole(three_words(geo,slab,u,half,p).integral);
            out[19+2*arm]+=r[2]/8;
            out[20+2*arm]+=r[1]/8;
        }
        if (frame==0 && arm==0) {
            support_audit(start,u,edges);
            if (old_trace(geo,u,half,old)!=out[2]) throw std::logic_error("old weight changed");
        }
    }
    out[27]=fingerprint[0]; out[28]=fingerprint[1];
    out[29]=old_trace(geo,field,mod(t+nt/2,nt),old);
    return out;
}

void fixture() {
    Geometry geo(l); Lattice full(l,nt,true), slab(l,width,false);
    Random rng(paired::outer_seed+paired::stream_offset(l,0));
    auto f=full.initialize(rng,false);
    for (int i=0;i<325;++i) full.sweep(f,beta,rng);
    const Two id=paired::field_id(f);
    double err=0;
    for (int t : {0,1,nt-1}) {
        const auto direct=volume_magnet(geo,full,f,t);
        Two sum{};
        for (int z=0;z<l;++z) {
            const auto q=three_words(geo,full,f,t,Plane(z));
            sum[0]+=whole(q.raw)[2]/std::sqrt(l);
            sum[1]+=whole(q.integral)[2]/std::sqrt(l);
        }
        for(int m=0;m<2;++m) err=std::max(err,std::abs(sum[m]-direct[m]));
    }
    if (err>3e-13) throw std::logic_error("layer and volume disagree");
    const Record sample=measure(geo,full,slab,f,id,0,0,0);
    std::cout<<std::setprecision(17)<<id[0]<<' '<<id[1]<<' '<<err<<' '<<sample[2]<<'\n';
}
}

int main(int argc,char** argv) {
    using namespace strata;
    if (argc==2 && std::string(argv[1])=="--fixture") {strata::fixture();return 0;}
    if (argc!=3) return 2;
    const int chain=std::stoi(argv[1]),frames=std::stoi(argv[2]);
    if (chain<0 || chain>=24 || frames<1 || frames>24) return 2;
    Geometry geo(l); Lattice box(l,nt,true),slab(l,width,false);
    Random rng(outer_base_seed+paired::stream_offset(l,chain));
    auto f=box.initialize(rng,chain%2);
    for (int i=0;i<320;++i) box.sweep(f,beta,rng);
    for (int j=0;j<frames;++j) {
        for (int n=0;n<5;++n) box.sweep(f,beta,rng);
        const auto id=paired::field_id(f);
        for(int k=0;k<cut_count;++k) {
            const auto row=measure(geo,box,slab,f,id,chain,j,k);
            std::cout.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
        }
    }
    return std::cout.good()?0:3;
}
