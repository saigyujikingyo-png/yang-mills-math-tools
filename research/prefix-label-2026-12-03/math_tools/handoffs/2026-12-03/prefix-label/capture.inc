// Inside circle::record. Read the two-end observables in the unmodified trajectory.
    std::vector<std::vector<double>> pl(n,std::vector<double>(3*V));
    std::vector<std::array<double,3>> sig(n);
    for(int i=0;i<n;i++){
        for(int k=0;k<3;k++){
            int j=(k+1)%3;
            for(int s=0;s<V;s++){
                pl[i][3*s+k]=dot(mul(U(i,s,k),U(i,step(s,k),j)),mul(U(i,s,j),U(i,step(s,j),k)));
                sig[i][k]+=loop[i][3*s+k]/V;
            }
            if(sig[i][k]==0)throw std::runtime_error("tie on axis");
        }
    }
    for(int d=2;d<=4;d++)if(2*d<=n){
        std::array<int,8> hist{};
        std::array<int,4> faces{};
        double gram=0.,mean=0.,mean2=0.,poly=0.;
        for(int x=0;x<n;x++){
            int y=(x+d)%n;
            int flips=0;
            for(int k=0;k<3;k++){
                if(sig[x][k]*sig[y][k]<0)flips++;
                poly+=sig[x][k]*sig[y][k]/(3*n);
            }
            hist[2*flips+(mag[x]+mag[y]>1.30)]++;
            for(int i=0;i<3*V;i++){
                double a=pl[x][i],b=pl[y][i];
                mean+=a/(n*3*V);mean2+=a*b/(n*3*V);
                gram+=loop[x][i]*loop[y][i]/(n*3*V);
                faces[(a>.70)*2+(b>.70)]++;
            }
        }
        if(std::abs(mean-out[0])>1.e-12)throw std::runtime_error("orientation");
        if(2*d==n && std::abs(gram-out[4])>1.e-12)throw std::runtime_error("diameter");
        std::cerr<<n<<','<<d;
        for(int k:hist)std::cerr<<','<<k;
        for(int k:faces)std::cerr<<','<<k;
        std::cerr<<','<<mean<<','<<mean2<<','<<gram<<','<<poly<<'\n';
    }
