// Six spatial sites per axis, eight in time. Only reads the existing Wilson frame.
    if(n!=8)throw std::runtime_error("time length");
    for(int typ=0;typ<2;typ++)for(int depth=1;depth<=2;depth++){
        std::array<double,17> outp{};
        for(int x=0;x<3;x++){
            const int y=(x+1)%3,z=(x+2)%3;
            auto raw=[&](int t,int s)->double {
                if(typ==1)return loop[t][3*s+z];
                return dot(mul(U(t,s,y),U(t,step(s,y),z)),mul(U(t,s,z),U(t,step(s,z),y)));
            };
            double f[8][V],g[8][V];
            for(int t=0;t<8;t++)for(int s=0;s<V;s++)f[t][s]=raw(t,s)-raw(t,step(s,y,2));
            for(int t=0;t<8;t++)for(int s=0;s<V;s++)g[t][s]=f[t][s]-f[t][step(s,x)];
            for(int t=0;t<8;t++){
                int l=(t+8-depth)%8,r=(t+depth)%8;
                auto trial=[&](int i){
                    double a=f[t][i],b=f[t][step(i,x)],c=f[t][step(i,x,2)];
                    double u=(a*a-2*b*b+c*c)/2,v=b*(a-c),w=std::hypot(u,v);
                    if(w>8+1.e-13)throw std::runtime_error("pointwise bound");
                    return std::array<double,4>{w?u/w:0.,w?v/w:0.,u/8.,v/8.};
                };
                for(int i=0;i<V;i++){
                    int j=step(i,x),k=step(i,x,2),a=step(i,x,5);
                    double X=f[l][i],Y=f[l][j],Z=f[l][k],xx=f[r][i],yy=f[r][j],zz=f[r][k];
                    auto q=trial(i),p=trial(a);
                    outp[0]+=X*xx;
                    outp[1]+=X*yy;
                    outp[2]+=X*zz;
                    outp[3]+=g[t][i]*g[t][i];
                    outp[4]+=g[t][i]*g[r][i];
                    outp[5]+=g[l][i]*g[r][i];
                    outp[6]+=(X-Z)*(xx-zz);
                    for(int b=0;b<2;b++){
                        outp[7+3*b]+=q[2*b]*(X*xx-2*Y*yy+Z*zz);
                        outp[8+3*b]+=q[2*b+1]*((X-Z)*yy+Y*(xx-zz));
                        outp[9+3*b]+=(q[2*b]-p[2*b])*(X*xx-Y*yy)+(q[2*b+1]-p[2*b+1])*(X*yy+Y*xx);
                    }
                    outp[13]+=f[t][i]*f[t][i];
                    outp[14]+=g[t][i]*g[l][i];
                    outp[15]+=Y*xx;
                    outp[16]+=Z*xx;
                }
            }
        }
        for(int b=0;b<2;b++)if(std::abs(outp[7+3*b]+outp[8+3*b]-outp[9+3*b])>1.e-8)
            throw std::runtime_error("matrix origin");
        std::cerr<<typ<<','<<depth;
        for(auto v:outp)std::cerr<<','<<v/(24*V);
        std::cerr<<'\n';
    }
