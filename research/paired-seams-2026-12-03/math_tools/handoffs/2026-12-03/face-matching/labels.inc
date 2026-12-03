// Existing n-periodic winding arrays. Keep one line per old frame.
    std::cerr<<std::setprecision(17);
    for(int t=0;t<n;t++){
        int label=0;
        for(int k=0;k<3;k++){
            double v=0;
            for(int j=0;j<V;j++)v+=loop[t][3*j+k];
            if(v==0)throw std::logic_error("zero winding");
            if(v<0)label|=1<<k;
            if(std::abs(v/V)>=0.16)label|=1<<(k+3);
        }
        std::cerr<<label<<',';
    }
    for(int t=0;t<n/2;t++)for(int k=0;k<3;k++){
        double tprod=0;
        for(int j=0;j<V;j++)
            tprod+=loop[t][3*j+k]*loop[t+n/2][3*j+k];
        std::cerr<<tprod/V<<((t==n/2-1&&k==2)?'\n':',');
    }
