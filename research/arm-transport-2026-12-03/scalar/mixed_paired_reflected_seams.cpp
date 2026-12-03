// Two replicas with two antipodal genuine positive Wilson seams and four time fields per seam.
#define YM_INTERNAL_RESPONSE_NO_MAIN
#include "mixed_paired_internal_response.cpp"

namespace reflected {
using response::Field;
using response::SpinMean;
constexpr double beta=response::beta;
struct Group {int lo,hi,arm,branch;};
struct ArmRng {
    Random bulk;
    std::array<Random,4> seam;
    explicit ArmRng(std::uint64_t s):bulk(s),seam{Random(s+1923337),Random(s+9489323),
                                                Random(s+25055781),Random(s+71895117)}{}
};
struct Scores {double raw=0,rb=0;};

class CirclePair {
    static constexpr int m=6;
    int l,v,space_edges;
    std::array<double,9> weights;
    std::vector<Group> groups;
    std::vector<response::Incidence> paths;
    std::vector<response::Plaq> faces;
    std::vector<std::array<int,2>> vertices;
    std::vector<int> anchors;
    std::array<std::vector<int>,2> bulk;
    std::array<std::array<std::array<std::vector<int>,2>,4>,2> seams;
    int plane(int i,int time)const{return i*m+time;}
    int spatial(int p,int x,int dir)const{return 3*(p*v+x)+dir;}
    int temporal(int g,int x)const{return space_edges+g*v+x;}
    int plus(int x,int d)const{
        int step=d==0?1:d==1?l:l*l;return x+step*(x/step%l==l-1?1-l:1);
    }
    static int arm_time(int t){return t>=1&&t<=3?0:1;}
    static Q read(const Field& f,int e){return e>0?f[e-1]:inverse(f[-e-1]);}
    void add_face(Loop w,int group){
        faces.push_back({w,group});
        for(int j=0;j<4;++j){
            auto& dest=paths[std::abs(w[j])-1];
            if(dest.count>=8)throw std::logic_error("excess incident faces");
            int a=w[(j+1)%4],b=w[(j+2)%4],c=w[(j+3)%4];
            dest.route[dest.count++]={w[j]>0?std::array<int,3>{-c,-b,-a}:std::array<int,3>{a,b,c},group};
        }
    }
    template<bool weighted> Q staple(const Field& f,int e)const{
        Q out{};
        const auto& p=paths[e];
        for(int i=0;i<p.count;++i){
            const auto& a=p.route[i];const auto& path=a.path;
            Q z=mul(mul(read(f,path[0]),read(f,path[1])),read(f,path[2]));
            if constexpr(weighted){for(int j=0;j<4;++j)out[j]+=weights[a.group]*z[j];}
            else{for(int j=0;j<4;++j)out[j]+=z[j];}
        }
        return out;
    }
    static void draw(Q& edge,Q H,double r,double c,Random& rng){
        if(r==0||c==0){edge=rng.haar();return;}
        for(double& u:H)u/=r;
        edge=mul(H,rng.central(c*r));
    }
    void bulk_updated(Field& f,const std::vector<int>& links,Random& rng)const{
        for(int e:links){Q h=staple<true>(f,e);draw(f[e],h,std::sqrt(dot(h,h)),beta,rng);}
    }
    int group_num(int lo,int hi)const{
        for(unsigned g=0;g<groups.size();++g)if(groups[g].lo==lo&&groups[g].hi==hi)return int(g);
        throw std::logic_error("time group not found");
    }
public:
    CirclePair(int side,double s,double t):l(side),v(l*l*l),space_edges(2*m*3*v),
        weights{1,1-s,1-s,s,s,1-t,1-t,t,t}{
        if(l%2||l<4)throw std::invalid_argument("even L>=4");
        for(int time=0;time<m;++time){
            int next=(time+1)%m,arm=arm_time(time);
            for(int copy=0;copy<2;++copy)
                groups.push_back({plane(copy,time),plane(copy,next),arm,time==2||time==5?copy:-1});
            if(time==2||time==5)for(int copy=0;copy<2;++copy)
                groups.push_back({plane(copy,time),plane(1-copy,next),arm,2+copy});
        }
        paths.resize(space_edges+groups.size()*v);vertices.resize(paths.size());
        for(int p=0;p<2*m;++p)for(int x=0;x<v;++x)for(int i=0;i<3;++i){
            int e=spatial(p,x,i),time=p%m;vertices[e]={p*v+x,p*v+plus(x,i)};
            if(time==1||time==4)anchors.push_back(e);else bulk[arm_time(time)].push_back(e);
            for(int j=i+1;j<3;++j)add_face({e+1,spatial(p,plus(x,i),j)+1,-spatial(p,plus(x,j),i)-1,-spatial(p,x,j)-1},0);
        }
        for(unsigned g=0;g<groups.size();++g){
            auto [lo,hi,arm,branch]=groups[g];int w=branch<0?0:1+4*arm+branch;
            for(int x=0;x<v;++x){
                int e=temporal(g,x);vertices[e]={lo*v+x,hi*v+x};
                if(branch<0)bulk[arm].push_back(e);
                else seams[arm][branch][(x%l+x/l%l+x/(l*l))%2].push_back(e);
                for(int i=0;i<3;++i)add_face({e+1,spatial(hi,x,i)+1,-temporal(g,plus(x,i))-1,-spatial(lo,x,i)-1},w);
            }
        }
        if(groups.size()!=16||int(faces.size())!=84*v||int(anchors.size())!=12*v||
                int(bulk[0].size())!=16*v||int(bulk[1].size())!=16*v)
            throw std::logic_error("wrong double circle geometry");
    }
    Field initialize(Random& rng,bool hot)const{
        Field f(paths.size(),identity);if(hot)for(auto& edge:f)edge=rng.haar();return f;
    }
    template<bool measure> Scores update_seam(Field& f,int arm,ArmRng& rng,
                                              const SpinMean& diagonal,const SpinMean& cross)const{
        Scores res;
        for(int b=0;b<4;++b){
            const auto& moment=b<2?diagonal:cross;
            double coeff=beta*(b<2?-1:1);
            double raw=0,mean=0,c=beta*weights[1+4*arm+b];
            for(int p=0;p<2;++p)for(int e:seams[arm][b][p]){
                Q h=staple<false>(f,e);double r=std::sqrt(dot(h,h));
                if constexpr(measure){if(p==0)raw+=dot(f[e],h);mean+=.5*moment(r);}
                draw(f[e],h,r,c,rng.seam[b]);
            }
            if constexpr(measure){res.raw+=coeff*raw;res.rb+=coeff*mean;}
        }
        return res;
    }
    void update_bulk(Field& f,int a,ArmRng& r)const{bulk_updated(f,bulk[a],r.bulk);}
    void sweep(Field& f,Random& anchor,std::array<ArmRng*,2> rng,const SpinMean& diagonal,const SpinMean& cross)const{
        bulk_updated(f,anchors,anchor);
        for(int arm=0;arm<2;++arm){update_bulk(f,arm,*rng[arm]);update_seam<false>(f,arm,*rng[arm],diagonal,cross);}
    }
    std::array<double,9> actions(const Field& f)const{
        std::array<double,9> a{};
        for(const auto& face:faces){
            const auto& p=face.loop;
            a[face.group]+=mul(mul(read(f,p[0]),read(f,p[1])),mul(read(f,p[2]),read(f,p[3])))[0];
        }
        return a;
    }
    void check()const{
        Random r(816251655);Field f=initialize(r,true),g=f,sw=f,ref=f,swshift=f;
        std::vector<Q> vg(2*m*v);for(auto& q:vg)q=r.haar();
        auto flip=[](int p){int time=p%6,copy=p/6;return 6*(time<3?1-copy:copy)+time;};
        auto reflect=[](int p){return 6*(p/6)+(8-p%6)%6;};
        auto shift_flip=[&](int p){int q=flip(p);return 6*(q/6)+(q%6+3)%6;};
        for(int p=0;p<2*m;++p)for(int x=0;x<v;++x)for(int i=0;i<3;++i){
            sw[spatial(flip(p),x,i)]=f[spatial(p,x,i)];
            ref[spatial(reflect(p),x,i)]=f[spatial(p,x,i)];
            swshift[spatial(shift_flip(p),x,i)]=f[spatial(p,x,i)];
        }
        for(unsigned g0=0;g0<groups.size();++g0){
            auto [lo,hi,arm,branch]=groups[g0];
            int gs=group_num(flip(lo),flip(hi)),gr=group_num(reflect(hi),reflect(lo));
            int gss=group_num(shift_flip(lo),shift_flip(hi));
            for(int x=0;x<v;++x){
                sw[temporal(gs,x)]=f[temporal(g0,x)];
                ref[temporal(gr,x)]=inverse(f[temporal(g0,x)]);
                swshift[temporal(gss,x)]=f[temporal(g0,x)];
            }
        }
        for(unsigned e=0;e<f.size();++e)g[e]=mul(mul(vg[vertices[e][0]],f[e]),inverse(vg[vertices[e][1]]));
        auto a=actions(f),gval=actions(g),as=actions(sw),ar=actions(ref),ass=actions(swshift);
        auto signed_score=[](const std::array<double,9>& z,int arm){int j=1+4*arm;return z[j+2]+z[j+3]-z[j]-z[j+1];};
        double error=std::max(std::abs(a[0]-as[0]),std::abs(a[0]-ar[0]));
        for(int arm=0;arm<2;++arm){
            error=std::max(error,std::abs(signed_score(a,arm)+signed_score(as,arm)));
            error=std::max(error,std::abs(signed_score(a,arm)-signed_score(ar,1-arm)));
            error=std::max(error,std::abs(signed_score(a,arm)+signed_score(ass,1-arm)));
            for(int b=0;b<4;++b)for(const auto& color:seams[arm][b]){
                double total=0;for(int e:color)total+=dot(f[e],staple<false>(f,e));
                error=std::max(error,std::abs(total-a[1+4*arm+b]));
            }
        }
        for(int j=0;j<9;++j)error=std::max(error,std::abs(a[j]-gval[j]));
        if(std::abs(weights[1]-weights[7])<1e-12){
            double da=0;for(int j=0;j<9;++j)da+=weights[j]*(a[j]-ass[j]);
            error=std::max(error,std::abs(da));
        }
        for(unsigned e=0;e<f.size();++e){
            Q orig=f[e],fresh=r.haar(),st=staple<true>(f,e);f[e]=fresh;
            auto val=actions(f);f[e]=orig;double delta=0;
            for(int j=0;j<9;++j)delta+=weights[j]*(val[j]-a[j]);
            error=std::max(error,std::abs(delta-dot(st,fresh)+dot(st,orig)));
        }
        for(int a0=0;a0<2;++a0)for(int b0=0;b0<2;++b0){
            std::array<bool,12> used{};std::vector<int> lengths;
            double ordinary=0;
            for(int origin=0;origin<12;++origin)if(!used[origin]){
                int at=origin,len=0;
                while(!used[at]){
                    used[at]=true;++len;int t=at%m,copy=at/m;
                    if((t==2&&a0)||(t==5&&b0))copy=1-copy;
                    int next=plane(copy,(t+1)%m),g=group_num(at,next);
                    for(int x=0;x<v;++x)for(int i=0;i<3;++i){
                        ordinary+=dot(mul(f[temporal(g,x)],f[spatial(next,x,i)]),
                                      mul(f[spatial(at,x,i)],f[temporal(g,plus(x,i))]));
                        for(int j=i+1;j<3;++j)
                            ordinary+=dot(mul(f[spatial(at,x,i)],f[spatial(at,plus(x,i),j)]),
                                          mul(f[spatial(at,x,j)],f[spatial(at,plus(x,j),i)]));
                    }
                    at=next;
                }
                lengths.push_back(len);
            }
            const std::vector<int> want=a0==b0?std::vector<int>{6,6}:std::vector<int>{12};
            if(lengths!=want)throw std::logic_error("incorrect physical corner cycles");
            double layered=a[0]+a[1+2*a0]+a[2+2*a0]+a[5+2*b0]+a[6+2*b0];
            error=std::max(error,std::abs(ordinary-layered));
        }
        if(error>2e-10)throw std::logic_error("gauge, reflection, flip or weighted staple mismatch");
        std::cout<<"faces "<<faces.size()<<" two ordinary/one double at corners; gauge/staple/reflection/swap error "<<error<<'\n';
    }
};

void run(int id,double s,double t,bool bench,bool aux=false){
    if(id<0||id>=12||(s!=.5&&s!=.25&&s!=0)||(t!=s&&!(s==.25&&t==.75)))
        throw std::invalid_argument("chain or two seam couplings");
    const std::uint64_t base=955133778513ULL+159191291ULL*id+24611596511ULL*int(4*s)
                            +(s==t?0:278316470599ULL);
    Random initial(base+180391),anchor(base+2555077);
    ArmRng a(base+2719513559ULL),b(base+7380796417ULL);
    std::array<ArmRng*,2> arms{&a,&b};
    CirclePair box(12,s,t);SpinMean diag(beta*(1-s)),cross(beta*s),diag_t(beta*(1-t)),cross_t(beta*t);
    auto f=box.initialize(initial,id%2);
    const int warm=bench?1:id%4<2?512:896,records=bench?1:(aux?64:128);
    for(int j=0;j<warm;++j)box.sweep(f,anchor,arms,diag,cross);
    std::cout<<std::setprecision(17)<<"draw,rawA,rawB,rb1A,rb1B,rb6A,rb6B,rb24A,rb24B,arm4A,arm4B,arm8A,arm8B,arm16A,arm16B,arm16rawA,arm16rawB,arm16rb6A,arm16rb6B\n";
    for(int k=0;k<records;++k){
        for(int j=0;j<4;++j)box.sweep(f,anchor,arms,diag,cross);
        std::array<std::array<double,2>,9> readout{};
        for(int side=0;side<2;++side){
            double raw_acc=0,six_acc=0,acc=0;
            for(int j=0;j<16;++j){
                box.update_bulk(f,side,*arms[side]);
                double sum=0;
                for(int n=0;n<24;++n){
                    auto p=box.update_seam<true>(f,side,*arms[side],side?diag_t:diag,side?cross_t:cross);
                    sum+=p.rb;
                    if(n==0){raw_acc+=p.raw;if(j==0){readout[0][side]=p.raw;readout[1][side]=p.rb;}}
                    if(n==5){six_acc+=sum/6;if(j==0)readout[2][side]=sum/6;}
                }
                acc+=sum/24;
                if(j==0)readout[3][side]=acc;
                if(j==3)readout[4][side]=acc/4;
                if(j==7)readout[5][side]=acc/8;
                if(j==15)readout[6][side]=acc/16;
            }
            readout[7][side]=raw_acc/16;readout[8][side]=six_acc/16;
        }
        std::cout<<k;
        for(const auto& pair:readout)std::cout<<','<<pair[0]<<','<<pair[1];
        std::cout<<'\n';
    }
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){
        reflected::CirclePair(4,.5,.5).check();reflected::CirclePair(4,0.,.25).check();
        reflected::CirclePair(4,.25,.75).check();reflected::CirclePair(4,0.,1.).check();
    }else if((argc==4||argc==5)&&(std::string(argv[1])=="run"||std::string(argv[1])=="bench"||std::string(argv[1])=="aux"))
        reflected::run(std::stoi(argv[2]),std::stod(argv[3]),std::stod(argc==5?argv[4]:argv[3]),
                       std::string(argv[1])=="bench",std::string(argv[1])=="aux");
    else throw std::invalid_argument("check or run/bench chain coordinate");
}
