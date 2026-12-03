// Included after the frozen ten-circle routines, before their standalone main.
namespace ten {
using Rows = std::array<double,30>;
Rows lag(const Tape& f,int offset){
    Rows u{};
    for(int n=1;n<=5;n++)for(int b:{offset,offset+M})for(int sign:{-1,1}){
        const auto& l=f[(b-sign*(n/2)+T)%T];
        const auto& r=f[(b+sign*(n-n/2)+T)%T];
        for(int s=0;s<=5;s++){
            double v=0;
            for(int k=0;k<3;k++)for(int x=0;x<V;x++)
                v+=l[k][x]*(r[k][adv(x,k,s)]+r[k][adv(x,k,-s)]);
            u[6*(n-1)+s]+=v/(24*V);
        }
    }
    return u;
}
void line(int i,bool fixture){
    boundary::Lattice lat(L,T,true);
    auto seed=812475026398319ULL+1000003ULL*i;
    Random outer(seed),a(seed+70000000001ULL),b(seed+150000000019ULL);
    Field f=lat.initialize(outer,i%2);
    int warm=fixture?3:(i%2?1024:768), inner=fixture?3:80;
    for(int j=0;j<warm;++j)lat.sweep(f,beta,outer);
    for(int n=0;n<(fixture?1:72);n++){
        for(int j=0;j<5;j++)lat.sweep(f,beta,outer);
        int offset=(i+n)%M;
        Field w=f;
        Tape raw{},avg{};
        auto dump=[&](){if(fixture)std::cout.write(reinterpret_cast<const char*>(w.data()),w.size()*sizeof(Q));};
        dump();
        for(int t=0;t<T;t++){
            raw[t]=shear(w,t);
            if(t%M==offset)avg[t]=raw[t];
        }
        for(int step=0;step<inner;step++){
            for(int t=0;t<T;t++){
                int r=(t+T-offset)%T;
                Random& gen=r<M?a:b;
                for(int x=t*V;x<(t+1)*V;x++)for(int k=0;k<4;k++)
                    if(!k||r%M)lat.update_edge(w,4*x+k,beta,gen);
            }
            dump();
            for(int t=0;t<T;t++)if(t%M!=offset){
                auto y=shear(w,t);
                for(int k=0;k<3;k++)for(int x=0;x<V;x++)avg[t][k][x]+=y[k][x]/inner;
            }
        }
        auto m=moments(raw,offset);auto v=lag(avg,offset);
        std::cout.write(reinterpret_cast<const char*>(m.data()),5*sizeof(double));
        std::cout.write(reinterpret_cast<const char*>(v.data()),sizeof(v));
    }
}
}
int main(int argc,char** argv){
    if(argc!=3)return 1;
    ten::line(std::stoi(argv[1]),std::stoi(argv[2])!=0);
    return 0;
}
