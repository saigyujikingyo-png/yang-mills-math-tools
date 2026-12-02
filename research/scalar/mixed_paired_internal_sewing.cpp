// Two circles sewn in the interior, with one common electric layer removed in both topologies.
#define YM_SEWN_NO_MAIN
#include "mixed_paired_sewn.cpp"
#include <chrono>

namespace internal_sewing {
using sewn::Field;
using sewn::Plaquette;

double log_z(double x){
    const double square=x*x/4;
    double term=1,tail=0;
    for(int k=1;k<=48;++k){
        term*=square/(k*(k+1.));tail+=term;
        if(term<1e-17*(1+tail))break;
    }
    return std::log1p(tail);
}

class Geometry {
    int L,m,V,cut;
    sewn::Box layout;
    std::array<std::vector<Plaquette>,3> faces;
    std::vector<sewn::Incident> incident;
    std::vector<int> active;
    std::array<std::array<std::vector<int>,2>,2> seam_edges;
    int next(int x,int i)const{
        const int stride=i==1?1:(i==2?L:L*L);
        return x+stride*((x/stride%L+1)%L-x/stride%L);
    }
    int temporal(int sheet,int x,int group)const{
        return group==1?4*((sheet*m+m-1)*V+x):8*m*V+sheet*V+x;
    }
    void add(int group,const Plaquette& p){
        faces[group].push_back(p);
        for(int i=0;i<4;++i){
            auto& use=incident[p[i]/2];
            if(use.size==8)throw std::runtime_error("Wilson staple degree");
            int a=p[(i+1)%4],b=p[(i+2)%4],c=p[(i+3)%4];
            use.paths[use.size++]=(p[i]&1)?sewn::Staple{a,b,c,group,-1}:sewn::Staple{c^1,b^1,a^1,group,-1};
        }
    }
    Q local(const Field& f,int e,const std::array<double,3>& weights)const{
        Q h{};const auto& use=incident[e];
        for(int j=0;j<use.size;++j){
            const auto& p=use.paths[j];Q v=mul(mul(f[p.a],f[p.b]),f[p.c]);
            for(int a=0;a<4;++a)h[a]+=weights[p.group]*v[a];
        }
        return h;
    }
    double sum(const Field& f,int group)const{
        double total=0;for(const auto& p:faces[group])total+=sewn::value(f,p);return total;
    }
public:
    Geometry(int side,int length):L(side),m(length),V(L*L*L),cut(m+m/2-1),layout(L,m),incident(layout.degrees()){
        if(L%2 || m<4)throw std::invalid_argument("even space, length at least four");
        layout.ordinary_faces(false,[&](Plaquette p,int t,int,int i,int){
            if(i==0 && t==cut)return;
            add(i==0 && t%m==m-1?1:0,p);
        });
        layout.ordinary_faces(true,[&](Plaquette p,int t,int,int i,int){
            if(i==0 && t%m==m-1)add(2,p);
        });
        for(int e=0;e<int(incident.size());++e)if(incident[e].size)active.push_back(e);
        for(int sheet=0;sheet<2;++sheet)for(int x=0;x<V;++x)for(int group=1;group<=2;++group){
            int e=temporal(sheet,x,group),color=(x%L+x/L%L+x/(L*L))%2;
            if(incident[e].size!=6)throw std::logic_error("seam degree");
            for(int j=0;j<6;++j)if(incident[e].paths[j].group!=group)throw std::logic_error("seam groups");
            seam_edges[group-1][color].push_back(e);
        }
        if(faces[0].size()!=size_t((12*m-9)*V)||faces[1].size()!=size_t(6*V)||faces[2].size()!=size_t(6*V))
            throw std::logic_error("wrong geometric face counts");
    }
    Field initial(Random& rng,bool hot)const{return layout.initial(rng,hot);}
    void sweep(Field& f,Random& rng,double beta,double lambda)const{
        std::array<double,3>w{1,1-lambda,lambda};
        for(int e:active){
            auto h=local(f,e,w);double r=std::sqrt(dot(h,h));
            if(r==0)sewn::install(f,2*e,rng.haar());
            else{for(double& v:h)v/=r;sewn::install(f,2*e,mul(h,rng.central(beta*r)));}
        }
    }
    double score(const Field& f,double beta)const{return beta*(sum(f,2)-sum(f,1));}
    // A plus/minus step can be evaluated even just outside [0,1]; only interior directions are analyzed.
    std::array<double,4> marginal_steps(const Field& f,double beta,double lambda,double delta)const{
        std::array<double,4> ratios{};
        for(int group=1;group<=2;++group){
            const double w=group==1?1-lambda:lambda,change=group==1?-delta:delta;
            for(int color=0;color<2;++color)for(int e:seam_edges[group-1][color]){
                Q s=local(f,e,{1,1,1});const double a=beta*std::sqrt(dot(s,s));
                double old=log_z(a*w);
                ratios[color]+=log_z(a*(w+change))-old;
                ratios[2+color]+=log_z(a*(w-change))-old;
            }
        }
        return ratios;
    }
    void check()const{
        Random rng(332570319);auto f=initial(rng,true),fresh=initial(rng,true),rotated=f;
        std::vector<Q> g(2*m*V);for(auto& v:g)v=rng.haar();
        for(int t=0;t<2*m;++t)for(int x=0;x<V;++x){
            int s=t*V+x;
            for(int i=0;i<4;++i){
                int head=i?(t*V+next(x,i)):((t/m*m+(t+1)%m)*V+x),e=8*s+2*i;
                sewn::install(rotated,e,mul(mul(g[s],f[e]),inverse(g[head])));
            }
            if(t%m==m-1){int e=2*temporal(t/m,x,2);sewn::install(rotated,e,mul(mul(g[s],f[e]),inverse(g[(1-t/m)*m*V+x])));}
        }
        // Independently concatenate open time paths and one ordinary cycle in natural order.
        auto sequence=[&](bool crossed){
            std::vector<std::vector<int>> paths;
            std::vector<int> arc;
            for(int t=cut+1;t<2*m;++t)arc.push_back(t);
            if(crossed)for(int t=0;t<m;++t)arc.push_back(t);
            for(int t=m;t<=cut;++t)arc.push_back(t);
            paths.push_back(arc);
            if(!crossed){std::vector<int> cycle(m);std::iota(cycle.begin(),cycle.end(),0);paths.push_back(cycle);}
            double energy=0;
            for(size_t j=0;j<paths.size();++j){const auto& times=paths[j];
                for(size_t a=0;a<times.size();++a){int t=times[a];
                    for(int x=0;x<V;++x){
                        auto edge=[&](int time,int site,int dir){return 2*(4*(time*V+site)+dir);};
                        for(int i=1;i<4;++i)for(int k=i+1;k<4;++k)
                            energy+=sewn::value(f,{edge(t,x,i),edge(t,next(x,i),k),edge(t,next(x,k),i)^1,edge(t,x,k)^1});
                        if(j==0 && a+1==times.size())continue;
                        int top=times[(a+1)%times.size()];
                        auto time_edge=[&](int at){return crossed && t%m==m-1?2*temporal(t/m,at,2):edge(t,at,0);};
                        for(int i=1;i<4;++i)energy+=sewn::value(f,{time_edge(x),edge(top,x,i),time_edge(next(x,i))^1,edge(t,x,i)^1});
                    }
                }
            }
            return energy;
        };
        double error=0,staple_error=0,rb_error=0;
        for(int group=0;group<3;++group)error=std::max(error,std::abs(sum(f,group)-sum(rotated,group)));
        for(int k=0;k<2;++k)error=std::max(error,std::abs(sequence(k)-sum(f,0)-sum(f,k+1)));
        std::array<double,3>w{1,.63,.37};std::vector<double> changes(incident.size());
        for(int group=0;group<3;++group)for(const auto& p:faces[group]){
            const double old=sewn::value(f,p);
            for(int j:p){int e=j&~1;auto save=f[e];sewn::install(f,e,fresh[e]);
                changes[e/2]+=w[group]*(sewn::value(f,p)-old);sewn::install(f,e,save);}
        }
        for(int e:active){auto h=local(f,e,w);staple_error=std::max(staple_error,std::abs(changes[e]-dot(h,fresh[2*e])+dot(h,f[2*e])));}
        auto a=marginal_steps(f,2.299188,.37,1./96),b=marginal_steps(rotated,2.299188,.37,1./96);
        auto reverse=marginal_steps(f,2.299188,.37+1./96,1./96);
        for(int i=0;i<4;++i)rb_error=std::max(rb_error,std::abs(a[i]-b[i]));
        for(int i=0;i<2;++i)rb_error=std::max(rb_error,std::abs(a[i]+reverse[2+i]));
        for(double x:{.001,.8,5.,13.9})rb_error=std::max(rb_error,std::abs(log_z(x)-std::log(2*std::cyl_bessel_i(1.,x)/x)));
        std::cout<<"endpoint and gauge "<<error<<" staple "<<staple_error<<" marginal and reversal "<<rb_error<<'\n';
        if(std::max({error,staple_error,rb_error})>1e-9)throw std::logic_error("geometry check");
    }
};
}

int main(int argc,char** argv){
    using namespace internal_sewing;
    if(argc==2 && std::string(argv[1])=="check"){Geometry(4,6).check();Geometry(12,6).check();return 0;}
    if(argc!=3)return 2;
    const int segment=std::stoi(argv[1]),chain=std::stoi(argv[2]);
    if(segment<0||segment>=8||chain<0||chain>=8)return 2;
    constexpr int nodes=13;constexpr double beta=2.299188,step=1./96;
    const int warm=chain%4<2?192:384,records=128;
    Geometry box(12,6);Random rng(9370594728393ULL+471367ULL*segment+218381ULL*chain);
    std::vector<Field> fields;for(int j=0;j<nodes;++j)fields.push_back(box.initial(rng,chain%2));
    std::array<double,nodes> score{};std::array<int,nodes> label{};std::iota(label.begin(),label.end(),0);
    std::array<int,nodes-1> accept{},tries{};
    std::cout<<std::setprecision(15)<<"record,node,walker,S,plus_even,plus_odd,minus_even,minus_odd\n";
    for(int k=1;k<=warm+4*records;++k){
        for(int j=0;j<nodes;++j){box.sweep(fields[j],rng,beta,(segment*12+j)*step);score[j]=box.score(fields[j],beta);}
        for(int j=k%2;j<nodes-1;j+=2){
            if(k>warm)++tries[j];
            if(std::log(rng.uniform())<step*(score[j]-score[j+1])){
                std::swap(fields[j],fields[j+1]);std::swap(score[j],score[j+1]);std::swap(label[j],label[j+1]);
                if(k>warm)++accept[j];
            }
        }
        if(k>warm && (k-warm)%4==0)for(int j=0;j<nodes;++j){
            auto ratios=box.marginal_steps(fields[j],beta,(segment*12+j)*step,step);
            std::cout<<(k-warm)/4-1<<','<<j<<','<<label[j]<<','<<score[j];
            for(double a:ratios)std::cout<<','<<a;
            std::cout<<'\n';
        }
    }
    std::cout<<"# swaps";for(int j=0;j<nodes-1;++j)std::cout<<' '<<accept[j]<<'/'<<tries[j];std::cout<<'\n';
}
