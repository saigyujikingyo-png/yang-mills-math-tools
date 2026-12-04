// Full transverse positions are summed first. The two words share each branch.
#include "z2-frozen-engine.hpp"
#define main previous_plane_entry
#include "../prefix34-measure/plane.cpp"
#undef main
#include "field.hpp"

namespace assay {
using namespace plane34;
using Word=std::array<double,2>;
using Gram=std::array<double,3>;
using Out=std::array<double,48>;
constexpr int nbranches=8;

double trace(const Geometry& g,const Field& f,int t,int x,int a,int k,int height){
    const int right=g.right[x][a],up=g.right[x][k];
    auto link=[&](int y,int axis)->const Q& {return f[spatial_edge(g,t,y,axis)];};
    const Q lower=mul(link(x,a),link(right,k));
    if(height==1)return dot(lower,mul(link(x,k),link(up,a)));
    return dot(mul(lower,link(g.right[right][k],k)),
               mul(mul(link(x,k),link(up,k)),link(g.right[up][k],a)));
}

Word site(const Geometry& g,const Field& f,const Cut& cut,int xy){
    const int l=g.l,plane=l*l,x=cut.z*plane+xy;
    const int before=wrap(cut.z-1,l)*plane+xy;
    Word out{trace(g,f,cut.time,x,0,2,1)-trace(g,f,cut.time,x,1,2,1),0};
    for(int r=0;r<3;++r){
        const int k=(r+2)%3, base=k==2?before:x;
        const double oriented=trace(g,f,cut.time,base,r,k,2)-trace(g,f,cut.time,base,(r+1)%3,k,2);
        out[1]+=(r==0?2.:-1.)*oriented/3;
    }
    return out;
}

struct Reads {
    std::vector<Word> planes,sites;
};

Reads read(const Geometry& g,const Field& f,const std::vector<Cut>& cuts){
    Reads out;
    out.planes.reserve(cuts.size());out.sites.reserve(cuts.size()*g.l*g.l);
    for(const auto& cut:cuts){
        Word sum{};
        for(int xy=0;xy<g.l*g.l;++xy){
            const auto v=site(g,f,cut,xy);
            out.sites.push_back(v);
            for(int i=0;i<2;++i)sum[i]+=v[i];
        }
        for(double& a:sum)a/=g.l;
        out.planes.push_back(sum);
    }
    return out;
}

// The selected links have no common plaquettes. All loops are multi-affine in them.
Reads color(const Geometry& g,const Lattice& box,const Field& f,const std::vector<Cut>& cuts){
    Field y=f;
    for(auto cut:cuts)for(int xy=0;xy<g.l*g.l;++xy){
        const int x=cut.z*g.l*g.l+xy;
        if(!selected(g,x))continue;
        const int e=spatial_edge(g,cut.time,x,2);
        auto a=staple(box,f,e);
        for(int k=0;k<4;++k)y[e][k]=a.h[k]*a.scale;
    }
    return read(g,y,cuts);
}

void gram(Out& out,int index,const Word& a,const Word& b,double weight){
    out[index]+=weight*a[0]*b[0];
    out[index+1]+=weight*(a[0]*b[1]+a[1]*b[0])/2;
    out[index+2]+=weight*a[1]*b[1];
}

using Pairs=std::array<std::array<Reads,2>,nbranches>;

// Four coordinates in the order AM, AR', BM, BR'. AB need not be word-symmetric.
void independent(Out& out,const Pairs& sample,bool sites,int target,bool same){
    const size_t size=sites?sample[0][0].sites.size():sample[0][0].planes.size();
    for(size_t pos=0;pos<size;++pos){
        std::array<double,4> sum{};
        std::array<double,10> within{};
        for(const auto& branch:sample){
            std::array<double,4> row{};
            for(int k=0;k<2;++k){
                const auto& v=sites?branch[k].sites[pos]:branch[k].planes[pos];
                for(int i=0;i<2;++i)row[2*k+i]=v[i];
            }
            int index=0;
            for(int i=0;i<4;++i){
                sum[i]+=row[i];
                for(int j=i;j<4;++j)within[index++]+=row[i]*row[j];
            }
        }
        int index=0;
        for(int i=0;i<4;++i)for(int j=i;j<4;++j){
            const double value=same?within[index]/nbranches:
                (sum[i]*sum[j]-within[index])/(nbranches*(nbranches-1));
            out[target+index]+=value/size;
            ++index;
        }
    }
}

Out measure(const Geometry& g,const Lattice& box,const Field& f,int id,int frame){
    Out out{};
    const int l=g.l;
    std::array<Word,nt> global{};
    for(int t=0;t<nt;++t){
        std::vector<Cut> slices;
        for(int z=0;z<l;++z)slices.push_back({t,z});
        const auto words=read(g,f,slices);
        for(auto v:words.planes){
            gram(out,0,v,v,1./(l*nt));
            for(int i=0;i<2;++i)global[t][i]+=v[i]/std::sqrt(l);
        }
        if(frame==0){
            const auto ref=spatial_words(g,f,t);
            const auto& r=ref.rectangle;
            if(std::abs(global[t][0]-ref.magnetic[0])>3e-13 ||
               std::abs(global[t][1]-(r[0]-(r[0]+r[1]+r[2])/3))>3e-13)
                throw std::logic_error("plane-to-rest normalization");
        }
    }
    for(int t=0;t<nt;++t){
        for(int i=0;i<2;++i)for(int j=1;j<=2;++j)
            out[39+2*i+j-1]+=global[t][i]*(global[wrap(t+j,nt)][0]+global[wrap(t-j,nt)][0])
                               /(2*nt*std::sqrt(l));
        for(int j=2;j<=4;++j)out[43+j-2]+=global[t][0]*global[wrap(t+j,nt)][0]/nt;
    }
    const auto cuts=positions(l,id,frame);
    const auto raw=read(g,f,cuts),projected=color(g,box,f,cuts);
    for(size_t k=0;k<cuts.size();++k){
        gram(out,3,projected.planes[k],projected.planes[k],1./cuts.size());
        gram(out,6,raw.planes[k],raw.planes[k],1./cuts.size());
    }
    Pairs observations;
    for(int b=0;b<nbranches;++b){
        const auto seed=paired::branch_seed+paired::stream_offset(l,id)+10000ULL*frame+32ULL*b;
        Random common(mix(seed)), short_tail(mix(seed+1)),long_tail(mix(seed+2));
        Field walk=f;
        for(int j=0;j<2;++j)sweep(g,box,walk,cuts,true,common);
        Field short_arm=walk;
        for(int j=0;j<2;++j)sweep(g,box,short_arm,cuts,false,short_tail);
        observations[b][0]=color(g,box,short_arm,cuts);
        for(int j=0;j<4;++j)sweep(g,box,walk,cuts,true,long_tail);
        for(int j=0;j<2;++j)sweep(g,box,walk,cuts,false,long_tail);
        observations[b][1]=color(g,box,walk,cuts);
        if(frame==0&&b==0){
            check_support(g,f,short_arm,cuts,true);
            check_support(g,f,walk,cuts,true);
        }
    }
    independent(out,observations,false,9,false);
    independent(out,observations,false,19,true);
    independent(out,observations,true,29,false);
    auto digest=paired::field_id(f);
    out[46]=digest[0];out[47]=digest[1];
    return out;
}

void fixture(){
    test_color();
    for(int l:{4,6}){
        Geometry g(l);Lattice box(l,nt,true);Random rng(73914462+l);
        const auto f=box.initialize(rng,true);
        for(int z=0;z<l;++z){
            const std::vector<Cut> cuts{{3,z}};
            const auto means=color(g,box,f,cuts);
            Field fixed=f,actual=f;
            for(int xy=0;xy<l*l;++xy){
                const int x=z*l*l+xy;
                if(!selected(g,x))continue;
                const int e=spatial_edge(g,3,x,2);
                const auto h=box.edge_staple(f,e);
                const double r=std::sqrt(dot(h,h));
                const double c=r?std::cyl_bessel_i(2.,beta*r)/(r*std::cyl_bessel_i(1.,beta*r)):beta/4;
                for(int j=0;j<4;++j)fixed[e][j]=c*h[j];
                actual[e]=rng.haar();
            }
            const auto independent_mean=read(g,fixed,cuts),same=color(g,box,actual,cuts);
            for(int xy=0;xy<l*l;++xy){
                for(int i=0;i<2;++i){
                    const double y=means.sites[xy][i];
                    if(std::abs(independent_mean.sites[xy][i]-y)>1e-13||
                       std::abs(same.sites[xy][i]-y)>1e-13)
                        throw std::logic_error("simultaneous colour integration");
                }
                if(std::abs(means.sites[xy][0]-color_read(g,box,f,3,z*l*l+xy))>2e-13)
                    throw std::logic_error("round-34 plane anchor");
            }
        }
    }
}
}

#ifndef PAIRED_PREFIX_LIBRARY
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--check"){assay::fixture();return 0;}
    if(argc!=4)return 2;
    const int l=std::stoi(argv[1]),id=std::stoi(argv[2]),n=std::stoi(argv[3]);
    if(!paired::admit(l,id,n))return 3;
    Geometry g(l);Lattice box(l,nt,true);
    Random random(paired::outer_seed+paired::stream_offset(l,id));
    Field field=box.initialize(random,id%2);
    for(int j=0;j<320;++j)box.sweep(field,beta,random);
    for(int k=0;k<n;++k){
        for(int j=0;j<5;++j)box.sweep(field,beta,random);
        local::emit(assay::measure(g,box,field,id,k));
    }
    return std::cout.good()?0:4;
}
#endif
