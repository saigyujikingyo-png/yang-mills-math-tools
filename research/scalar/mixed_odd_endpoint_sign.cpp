// Read a bounded sign observable on each actual endpoint of the Wilson circle.
#define YM_ODD_WILSON_LIBRARY
#include "mixed_odd_wilson.cpp"

namespace endpoint_sign {
using Row=std::array<double,11>;
constexpr double threshold=.003;
double sign(double x){return (x>0.)-(x<0.);}
double clip(double h){return std::clamp(h/threshold,-1.,1.);}
Row read(const odd::Reader& obs,const slice::Box& box,const slice::Fields& f){
    Row a{};
    auto n=obs.walk(box,f,[&](int left,int right,double x,double y){
        int label=left*right;double h=x-y,sx=sign(x),sy=sign(y),cx=clip(x),cy=clip(y);
        a[0]+=(left-right)*h; a[1]+=h*h; a[2]+=label;
        a[3]+=label*sx*sy; a[4]+=label*(sx*sy-1); a[5]+=(left*sx+right*sy)/2;
        a[6]+=(sx*sy<0); a[7]+=label*cx*cy; a[8]+=label*(cx*cy-1);
        a[9]+=(left*cx+right*cy)/2; a[10]+=.5*((sx==0)+(sy==0));
    });
    for(auto& v:a)v/=n;
    return a;
}

void check(){
    Random rng(6211826867);double err=0.;
    for(int l:{3,6})for(int c=0;c<3;++c){
        int s=l/3,v=l*l*l;double j=std::array<double,3>{1.,-.75,.6}[c];
        slice::Box box(l,l,s,c);odd::Reader obs(l,c);smeared::SpatialAPE ape(l,l);
        auto f=box.initial(rng,true),sm=ape.apply(f,l==3?1:4);
        auto a=read(obs,box,sm);auto old=obs.measure(box,sm);
        auto eq=[&](double x,double y){err=std::max(err,std::abs(x-y));};
        eq(a[0],old[0]);eq(a[1],old[1]);eq(a[2],j);eq(a[3]-a[4],j);eq(a[7]-a[8],j);
        eq(a[10],0.);
        auto flat=read(obs,box,box.initial(rng,false));
        eq(flat[10],1.);eq(flat[3],0.);eq(flat[4],-j);
        std::vector<Q> omega(l*v);for(auto& g:omega)g=rng.haar();auto g=f,t=f,r=f;
        auto move=[&](int at,int width,int d){
            int x=at/width%l;return at+width*(slice::mod(x+d,l)-x);
        };
        auto refl=[&](int time,int at){
            int x=-(at%l)-(time>0)*s*(c>=1),y=-(at/l%l)-(time>0)*s*(c==2);
            return slice::mod(-time,l)*v+slice::mod(x,l)+l*slice::mod(y,l)+l*l*(at/(l*l));
        };
        for(int time=0;time<l;++time)for(int p=0;p<v;++p)for(int dir=1;dir<=3;++dir){
            int mu=dir==1?1:dir==2?l:l*l,at=time*v+p,next=time*v+move(p,mu,1),edge=2*(4*at+dir);
            slice::put(g,edge,mul(mul(omega[at],f[edge]),inverse(omega[next])));
            int up=time+1<l?at+v:move(move(p,1,s*(c>=1)),l,s*(c==2));
            slice::put(t,edge,f[2*(4*up+dir)]);
            int reverse=dir<=2,rs=refl(time,reverse?move(p,mu,1):p);
            slice::put(r,edge,f[2*(4*rs+dir)^reverse]);
        }
        for(const auto& trans:{g,t,r}){
            auto b=read(obs,box,ape.apply(trans,l==3?1:4));
            for(size_t k=0;k<a.size();++k)eq(a[k],b[k]);
        }
        if(err>1e-11)throw std::logic_error("sign measurement or geometry check failed");
        std::cout<<"L "<<l<<" seam "<<c<<" joint label "<<a[2]<<" max error "<<err<<"\n";
    }
}
}

int main(int argc,char** argv){
    using namespace endpoint_sign;
    if(argc==2&&std::string(argv[1])=="--check"){check();return 0;}
    if(argc!=8)return 2;
    int l=std::stoi(argv[1]),c=std::stoi(argv[2]),warm=std::stoi(argv[3]),count=std::stoi(argv[4]),
        stride=std::stoi(argv[5]),block=std::stoi(argv[6]);auto seed=std::stoull(argv[7]);
    if((l!=3&&l!=6)||c<0||c>2||warm<0||count<1||stride<1||block<1||count%(stride*block))return 2;
    double beta=l==3?2.299188:2.510363;int steps=l==3?1:4;slice::Box box(l,l,l/3,c);
    odd::Reader obs(l,c);smeared::SpatialAPE ape(l,l);Random rng(seed);auto f=box.initial(rng,seed%2);
    std::cout<<std::setprecision(15)<<"# L "<<l<<" seam "<<c<<" warm "<<warm<<" count "<<count
             <<" stride "<<stride<<" block "<<block<<" seed "<<seed<<" beta "<<beta<<" hot "<<seed%2
             <<"\n# sweep plaquette old_m old_M J sign_Y sign_C sign_mean disagreement clip_Y clip_C clip_mean ties\n";
    Row sum{};double plaquette=0;
    for(int i=1;i<=warm+count;++i){
        box.sweep(f,beta,rng);int t=i-warm;if(t<=0||t%stride)continue;
        auto row=read(obs,box,ape.apply(f,steps));for(size_t k=0;k<row.size();++k)sum[k]+=row[k];
        plaquette+=box.action(f)/(6.*l*l*l*l);
        if(t%(stride*block))continue;
        std::cout<<t<<' '<<plaquette/block;plaquette=0.;for(auto& v:sum){std::cout<<' '<<v/block;v=0.;}
        std::cout<<'\n';
    }
}
