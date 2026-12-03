// Compare direct Wilson measurements to an independent derivative and six-staple calculation.
#define YM_MASK_FIXTURE
#include "observe.cpp"

int main(int argc,char** argv){
    if(argc!=2)throw std::invalid_argument("fixture mean-table");
    Observer o(4,argv[1]);
    Random random(7712903651ULL);
    Field f=o.box.initialize(random,true);
    const int v=o.g.v, n=o.g.color.size();
    double score_error=0.,pin_error=0.,weight_error=0.,pin_change=0.;
    auto observe=[&](int t){
        Layer l(n);
        o.measure(f,t,l);
        return l;
    };
    auto check_source=[&](int t){
        Layer l=observe(t);
        auto ref=o.g.level(f,t,nt,&o.box);
        score_error=std::max({score_error,std::abs(l.left_score-ref.s0[0]-2*ref.sm[0]),
                              std::abs(l.right_score-ref.s0[0]-2*ref.sp[0])});
        for(int k=0;k<n;k++){
            int i=o.g.color[k],x=o.g.right[i][0];
            int b=v*t,p=v*((t+1)%nt),m=v*((t+nt-1)%nt);
            Q all=o.box.edge_staple(f,4*(b+i)+1);
            Q plus=mul(mul(f[4*(b+i)],f[4*(p+i)+1]),inverse(f[4*(b+x)]));
            Q minus=mul(mul(inverse(f[4*(m+i)]),f[4*(m+i)+1]),f[4*(m+x)]);
            for(int j=0;j<4;j++)all[j]-=plus[j]+minus[j];
            pin_error=std::max(pin_error,std::abs(dot(all,all)-l.strength2[k]));
        }
    };
    for(int t:{0,1,3,nt-1})check_source(t);
    Layer c=observe(0),a=observe(1),b=observe(3);
    for(int t:{1,3})for(int i=0;i<v;i++)if((i/o.g.l%o.g.l+i/(o.g.l*o.g.l))%2)
        o.box.update_edge(f,4*(t*v+i)+1,beta,random);
    Layer d=observe(0),aa=observe(1),bb=observe(3);
    for(int k=0;k<n;k++){
        weight_error=std::max({weight_error,std::abs(c.square[k]-d.square[k]),
                              std::abs(a.weight[k]-aa.weight[k]),std::abs(b.weight[k]-bb.weight[k])});
        pin_change=std::max(pin_change,std::abs(a.strength2[k]-aa.strength2[k]));
    }
    // Releasing the central colour also leaves the conditional future-field weights fixed.
    for(int i:o.g.color)o.box.update_edge(f,4*i+1,beta,random);
    aa=observe(1);bb=observe(3);
    for(int k=0;k<n;k++)weight_error=std::max({weight_error,std::abs(a.weight[k]-aa.weight[k]),
                                                std::abs(b.weight[k]-bb.weight[k])});
    for(int t:{0,1,3,nt-1})check_source(t);
    std::cout<<std::setprecision(15)<<"opposite-arm score "<<score_error<<" four-pin "<<pin_error
             <<" conditional-weight drift "<<weight_error<<" raw-field change "<<pin_change<<"\n";
    if(score_error>8e-13 || pin_error>3e-13 || weight_error>3e-13 || pin_change<1.)
        throw std::logic_error("single-link field or conditioning mismatch");
}
