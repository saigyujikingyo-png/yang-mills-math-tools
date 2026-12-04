// Two independent pinned Wilson path estimates per corner; the genuine
// reflected arms separately measure their discrepancy from the vacuum waves.
#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "../../../../scalar/mixed_paired_free_arc_boundary.cpp"
using boundary::Field;
using boundary::Lattice;
namespace {
constexpr double beta=2.299188;
constexpr int nt=288, inner_nt=14, nfeat=7;
using Vec=std::array<double,nfeat>;
using Point=std::array<Q,3>;
using Slice=std::vector<Point>;
template<std::size_t N> using Arr=std::array<double,N>;
using Three=Arr<3>;
template<std::size_t N,std::size_t K>
void outer(double *dst,const Arr<N>& a,const Arr<K>& b,double weight) {
    for(std::size_t i=0;i<N;i++) for(std::size_t j=0;j<K;j++) dst[i*K+j]+=weight*a[i]*b[j];
}
template<std::size_t N>
void gram(double *dst,const Arr<N>& a,const Arr<N>& b,double weight) {
    int k=0;
    for(std::size_t i=0;i<N;i++) for(std::size_t j=i;j<N;j++)
        dst[k++]+=weight*.5*(a[i]*b[j]+a[j]*b[i]);
}
template<std::size_t N> Arr<N> minus(Arr<N> x,const Arr<N>& y) {
    for(std::size_t i=0;i<N;i++) x[i]-=y[i];
    return x;
}
void addq(Q& x,const Q& y){for(int k=0;k<4;k++) x[k]+=y[k];}
struct Level {
    // Sum of each orientation divided by sqrt(volume), including both signs separately.
    Three x{},y{},word{},s0{},sp{},sm{};
    double el=0;
};
struct Geometry {
    int l,v;
    double root;
    std::vector<std::array<int,3>> right;
    std::vector<int> color;
    explicit Geometry(int side):l(side),v(l*l*l),root(std::sqrt(v)),right(v) {
        for(int x=0;x<v;++x){
            for(int j=0;j<3;++j){
                int step=std::array<int,3>{1,l,l*l}[j];
                right[x][j]=x+step*(x/step%l==l-1?1-l:1);
            }
            if((x/l%l+x/(l*l))%2==0) color.push_back(x);
        }
    }
    Slice center(const Field& f,int t) const {
        Slice x(v);
        for(int i=0;i<v;i++) for(int j=0;j<3;j++) x[i][j]=f[4*(t*v+i)+j+1];
        return x;
    }
    Level level(const Field& f,int t,int period,Lattice const* box=nullptr) const {
        Level o;
        int base=t*v, ahead=((t+1)%period)*v, before=((t+period-1)%period)*v;
        std::vector<std::array<Q,3>> g(box?v:0);
        for(int i=0;i<v;i++) {
            const Q& time=f[4*(base+i)];
            for(int j=0;j<2;j++) {
                int along=right[i][j],up=i,other=along;
                Q left=identity,tail=identity;
                const Q& start=f[4*(base+i)+j+1];
                double el=dot(mul(time,f[4*(ahead+i)+j+1]),mul(start,f[4*(base+along)]));
                o.el+=(j==0?el:-el);
                for(int k=0;k<3;k++) {
                    left=mul(left,f[4*(base+up)+3]);
                    tail=mul(tail,f[4*(base+other)+3]);
                    up=right[up][2]; other=right[other][2];
                    const Q& last=f[4*(base+up)+j+1];
                    double val=dot(mul(start,tail),mul(left,last));
                    (j==0?o.x:o.y)[k]+=val;
                    if(box && j==0) {
                        addq(g[i][k],mul(mul(left,last),inverse(tail)));
                        addq(g[up][k],mul(mul(inverse(left),start),tail));
                    }
                }
            }
        }
        for(int k=0;k<3;k++){
            o.x[k]/=root; o.y[k]/=root; o.word[k]=o.x[k]-o.y[k];
        }
        o.el/=root;
        if(box) for(int i:color) {
            int s=base+i,ri=right[i][0];
            const Q& u=f[4*s+1];
            const Q hp=mul(mul(f[4*s],f[4*(ahead+i)+1]),inverse(f[4*(base+ri)]));
            const Q hm=mul(mul(inverse(f[4*(before+i)]),f[4*(before+i)+1]),f[4*(before+ri)]);
            auto hs=box->edge_staple(f,4*s+1);
            for(int k=0;k<4;k++) hs[k]-=hp[k]+hm[k];
            for(int k=0;k<3;k++){
                auto grad=g[i][k]; double p=dot(u,grad);
                auto force=[&](const Q& h){return beta*(p*dot(u,h)-dot(grad,h))/root;};
                o.s0[k]+=3*p/root+force(hs); o.sp[k]+=force(hp); o.sm[k]+=force(hm);
            }
        }
        return o;
    }
    Vec reads(const std::vector<Level>& layer,int t,int dir) const {
        const int len=layer.size();
        auto at=[&](int j)->const Level& {return layer[(t+j+len)%len];};
        auto source=[&](int lag) {
            int j=dir>0?lag:-lag-2;
            return dir*(at(j).el-at(j+1).el+(at(j).word[0]-at(j+2).word[0])/2);
        };
        auto& first=at(dir);
        return {first.word[0],first.word[1],first.word[2],at(2*dir).word[0],
                source(1),source(5),source(9)};
    }
    Three endpoints(const std::vector<Level>& layer,int t) const {
        auto a=layer[(t+nt-1)%nt],b=layer[(t+1)%nt];
        double product=(a.x[0]*b.x[1]+b.x[0]*a.x[1]-a.y[0]*b.y[1]-b.y[0]*a.y[1])/(2*root);
        return {(a.word[0]+b.word[0])/2,(a.word[1]+b.word[1])/2,product};
    }
    Slice redraw(Slice x,const Field& f,const Lattice& box,int t,Random& rng) const {
        for(int i:color){
            Q h=box.edge_staple(f,4*(t*v+i)+1);
            double k=std::sqrt(dot(h,h));
            if(k==0) x[i][0]=rng.haar();
            else {for(double& z:h) z/=k; x[i][0]=mul(h,rng.central(beta*k));}
        }
        return x;
    }
};
using U64=std::uint64_t;
U64 mix(U64 z){
    z+=0x9e3779b97f4a7c15ULL;
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
struct Experiment {
    Geometry g;
    Lattice periodic,pinned;
    int chain;
    explicit Experiment(int l,int c):g(l),periodic(l,nt,true),pinned(l,inner_nt,false),chain(c){}
    Vec path(const Slice& x,U64 seed) const {
        Random rng(seed);
        Field f(4*g.v*inner_nt,identity);
        for(int t=0;t<inner_nt;t++) for(int i=0;i<g.v;i++) for(int k=0;k<3;k++)
            f[4*(t*g.v+i)+k+1]=x[i][k];
        Vec mean{};
        std::vector<Level> layers(inner_nt);
        for(int sweep=1;sweep<=14;sweep++){
            for(int t=0;t<inner_nt;t++) for(int i=0;i<g.v;i++) {
                int edge=4*(t*g.v+i);
                if(t+1<inner_nt) pinned.update_edge(f,edge,beta,rng);
                if(t>0) for(int k=1;k<=3;k++) pinned.update_edge(f,edge+k,beta,rng);
            }
            if(sweep>=8 && sweep%2==0){
                for(int t:{1,2,3,5,6,7,9,10,11}) layers[t]=g.level(f,t,inner_nt);
                auto a=g.reads(layers,0,1);
                for(int i=0;i<nfeat;i++) mean[i]+=a[i]/4;
            }
        }
        return mean;
    }
    // Layout and cross-products are also recorded in run.py and the proof.
    void measure(const Field& f,int frame) const {
        std::vector<Level> layer(nt);
        for(int t=0;t<nt;t++) layer[t]=g.level(f,t,nt,&periodic);
        Arr<6> score{}, endpoint{};
        Arr<21> transfer{}, with_endpoint{};
        Arr<28> realnorm{}, color{}, bias{}, trialnorm{}, pairs{};
        Arr<3> bare{};
        for(int t=0;t<nt;t++) {
            Vec left=g.reads(layer,t,-1),right=g.reads(layer,t,1);
            Three s{},minus_score{},plus_score{};
            for(int j=0;j<3;j++){
                s[j]=layer[t].s0[j]+layer[t].sp[j]+layer[t].sm[j];
                minus_score[j]=layer[t].s0[j]+2*layer[t].sm[j];
                plus_score[j]=layer[t].s0[j]+2*layer[t].sp[j];
            }
            gram(score.data(),s,s,1./nt);
            outer(transfer.data(),right,minus_score,.5/nt);
            outer(transfer.data(),left,plus_score,.5/nt);
            gram(realnorm.data(),left,right,1./nt);
            auto e=g.endpoints(layer,t);
            gram(endpoint.data(),e,e,1./nt);
        }
        for(int cut=0;cut<2;cut++){
            const int t=(17*frame+7*chain)%144+cut*144;
            const U64 stream=chain<4?0xb3281f9735f01d29ULL:0x79e840bc563a29f7ULL;
            const U64 base=stream+((chain*64ULL+frame)*2+cut)*256+g.l*32;
            Random reroll(mix(base+20));
            Slice x=g.center(f,t),y=g.redraw(x,f,periodic,t,reroll);
            std::array<std::array<Vec,2>,5> waves{};
            bool diag=cut==0 && frame%4==0;
            int id1=int(reroll.uniform()*g.color.size()),id2=int(reroll.uniform()*(g.color.size()-1));
            if(id2>=id1) id2++;
            for(int c=0;c<(diag?5:2);c++){
                Slice z=c==1?y:x;
                if(c==2 || c==4) z[g.color[id1]][0]=y[g.color[id1]][0];
                if(c==3 || c==4) z[g.color[id2]][0]=y[g.color[id2]][0];
                for(int b=0;b<2;b++) waves[c][b]=path(z,mix(base+2*c+b));
            }
            auto da=minus(waves[0][0],waves[1][0]),db=minus(waves[0][1],waves[1][1]);
            gram(color.data(),da,db,.25);
            auto left=g.reads(layer,t,-1),right=g.reads(layer,t,1);
            auto ep=g.endpoints(layer,t);
            for(int c=0;c<2;c++) {
                auto a=waves[c][0],b=waves[c][1];
                gram(trialnorm.data(),a,b,.25);
                gram(bias.data(),minus(a,left),minus(b,right),.125);
                gram(bias.data(),minus(a,right),minus(b,left),.125);
                outer(with_endpoint.data(),a,ep,.125);
                outer(with_endpoint.data(),b,ep,.125);
            }
            if(diag) {
                std::array<Vec,2> mixed{};
                for(int b=0;b<2;b++) for(int j=0;j<nfeat;j++)
                    mixed[b][j]=waves[0][b][j]-waves[2][b][j]-waves[3][b][j]+waves[4][b][j];
                gram(pairs.data(),mixed[0],mixed[1],.25);
            }
            // Exact central bare-word calibration uses the same selected redraw.
            Field patch(4*g.v*2,identity);
            for(int i=0;i<g.v;i++) for(int j=0;j<3;j++) patch[4*i+j+1]=y[i][j];
            Level ylevel=g.level(patch,0,2);
            Arr<2> bw{layer[t].word[0]-ylevel.word[0],layer[t].word[1]-ylevel.word[1]};
            gram(bare.data(),bw,bw,.25);
        }
        auto emit=[](const auto& a){for(double x:a) std::cout<<','<<x;};
        std::cout<<chain<<','<<frame;
        emit(score); emit(transfer); emit(realnorm); emit(endpoint); emit(color); emit(bias);
        emit(trialnorm); emit(with_endpoint); emit(pairs); emit(bare);
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    if(argc!=3) throw std::invalid_argument("usage: observe side chain");
    int side=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    if((side!=4 && side!=6)||chain<0||chain>=20) throw std::invalid_argument("frozen side/chain");
    Experiment e(side,chain);
    U64 base_seed=chain<4?5166378915391ULL:83622793571431ULL;
    Random rng(base_seed+1000000007ULL*side+1000003ULL*chain);
    Field f=e.periodic.initialize(rng,chain%2);
    for(int k=0;k<320;k++) e.periodic.sweep(f,beta,rng);
    std::cout<<std::setprecision(17);
    for(int i=0;i<32;i++){
        for(int k=0;k<5;k++) e.periodic.sweep(f,beta,rng);
        e.measure(f,i);
    }
    return 0;
}
