// Matched sites along the 6^4 circle. Index l is averaged only after multiplication.
    std::array<double,10> row{};
    for(int t=0;t<N;t++)for(int i=0;i<v;i++){
        double a=O[t][i],b=O[(t+3)%N][i];
        double c=O[(t+2)%N][i],d=O[(t+4)%N][i];
        if(a==0 || b==0)throw std::runtime_error("zero plaquette contrast");
        double x=a>0?1.:-1.,y=b>0?1.:-1.;
        const double z[]={a*a,a*b,a*(c+d)/2,b*(c+d)/2,
                          x*y,x*(c+d)/2,y*(c+d)/2,c*d,
                          std::abs(a),a*y};
        for(int h=0;h<10;h++)row[h]+=z[h]/(v*N);
    }
    s.obs=row;
