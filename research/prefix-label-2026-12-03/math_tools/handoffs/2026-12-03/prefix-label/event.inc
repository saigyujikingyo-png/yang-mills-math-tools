// record() on the unmodified six-layer chain. Rows are orbit averages within one frame.
    if(n!=6)throw std::runtime_error("only the six-layer circle");
    const int Knum[6]={18,7,3,2,3,7};
    for(int typ=0;typ<2;typ++){
        double C[6]={},B[4]={};
        for(int x=0;x<3;x++){
            int y=(x+1)%3,z=(x+2)%3;
            auto raw=[&](int t,int s)->double {
                if(typ==1)return loop[t][3*s+z];
                return dot(mul(U(t,s,y),U(t,step(s,y),z)),mul(U(t,s,z),U(t,step(s,z),y)));
            };
            double f[6][V];
            for(int t=0;t<6;t++)for(int s=0;s<V;s++)f[t][s]=raw(t,step(s,y))-raw(t,s);
            for(int t=0;t<6;t++){
                int l=(t+5)%6,r=(t+1)%6,v=(t+3)%6;
                double prod[V],w[V][2];
                for(int s=0;s<V;s++){
                    int j=step(s,x);
                    prod[s]=f[l][s]*f[r][s];
                    w[s][0]=std::abs(f[t][s])>std::abs(f[t][j]);
                    w[s][1]=std::abs(f[t][s]+f[v][s])>std::abs(f[t][j]+f[v][j]);
                    for(int h=0;h<6;h++)C[h]+=f[l][s]*f[r][step(s,x,h)];
                }
                for(int s=0;s<V;s++){
                    double d=prod[s]-prod[step(s,x)];
                    for(int j=0;j<2;j++){
                        B[j]+=w[s][j]*d;
                        for(int h=0;h<6;h++)B[2+j]+=Knum[h]*w[step(s,x,h)][j]*d/40.;
                    }
                }
            }
        }
        std::cerr<<typ;
        for(double c:C)std::cerr<<','<<c/(18*V);
        for(double b:B)std::cerr<<','<<b/(18*V);
        std::cerr<<'\n';
    }
