// Reconstruct each staple from eight direct evaluations of the whole spatial word.
#define YM_GROW_FIXTURE
#include "growing.cpp"
int main(){
    RGeometry o(4);
    Random rng(8991716502ULL);
    Field f=o.box.initialize(rng,true);
    const int v=o.g.v,t=0;
    auto actual=o.measure(f,t);
    Arr<5> left{},right{};
    Arr<15> cost{};
    for(int mu=1;mu<=2;mu++)for(int i=0;i<v;i++){
        int edge=4*i+mu,ix=o.g.right[i][mu-1];
        Q orig=f[edge],grad{},h=o.box.edge_staple(f,edge);
        auto magnetic=[&](){Level x=o.g.level(f,0,nt);return (mu==1?x.x[0]:x.y[0])*o.g.root;};
        for(int b=0;b<4;b++){
            Q basis{};basis[b]=1;f[edge]=basis;double plus=magnetic();
            f[edge][b]=-1;double minus=magnetic();
            grad[b]=.5*(plus-minus);
        }
        f[edge]=orig;
        const int m=(nt-1)*v,a=v;
        Q hp=mul(mul(f[4*i],f[4*(a+i)+mu]),inverse(f[4*ix]));
        Q hm=mul(mul(inverse(f[4*(m+i)]),f[4*(m+i)+mu]),f[4*(m+ix)]);
        double p=dot(grad,orig),sign=mu==1?1.:-1.;
        Arr<5> local{};
        for(int k=0;k<5;k++){
            double dp=std::pow(.5*p,k), ddp=k==0?0:.5*k*std::pow(.5*p,k-1);
            double total=0.,difference=0.;
            for(int axis=1;axis<4;axis++){
                Q basis{};basis[axis]=1;Q tangent=mul(basis,orig);
                double slope=dot(grad,tangent);
                total+=p*dp-ddp*slope*slope-beta*dp*slope*dot(h,tangent);
                difference-=beta*dp*slope*(dot(hm,tangent)-dot(hp,tangent));
            }
            local[k]=total/o.g.root;
            left[k]+=sign*.25*(total+difference)/o.g.root;
            right[k]+=sign*.25*(total-difference)/o.g.root;
        }
        int n=0;
        for(int j=0;j<5;j++)for(int k=j;k<5;k++)cost[n++]+=.25*local[j]*local[k];
    }
    double err=0.;
    for(int j=0;j<5;j++)err=std::max({err,std::abs(left[j]-actual.past[j]),
                                          std::abs(right[j]-actual.future[j])});
    for(int j=0;j<15;j++)err=std::max(err,std::abs(cost[j]-actual.cost[j]));
    std::cout<<std::setprecision(15)<<"five tangential derivatives and 15 Gram entries "<<err<<"\n";
    if(err>2e-11)throw std::logic_error("independent polynomial score check");
}
