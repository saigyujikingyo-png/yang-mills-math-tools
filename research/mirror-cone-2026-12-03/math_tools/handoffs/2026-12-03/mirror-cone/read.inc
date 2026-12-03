using Row=std::array<double,17>;
Row read(const Tape& f,int o){
    Row a{};
    for(int b:{o,o+4})for(int i=0;i<6;i++)for(int x=0;x<V;x++){
        int j=V*i+x,k=i/2,p=V*i+step(x,k,1),q=V*i+step(x,k,-1),m=V*i+step(x,k,4);
        auto v=[&](int t,int y){return f[(b+8+t)%8][y];};
        const double g=v(0,j),h=v(4,j);
        const double u[4]={v(-1,j),v(-3,j),v(-2,p),v(-2,q)};
        const double w[4]={v(1,j),v(3,j),v(2,p),v(2,q)};
        const double left[3]={u[0],v(-2,j),.25*(u[0]+u[1]+u[2]+u[3])};
        const double right[3]={w[0],v(2,j),.25*(w[0]+w[1]+w[2]+w[3])};
        int l=0;
        for(int s=0;s<3;s++){
            for(int t=s;t<3;t++)
                a[l++]+=.5*(left[s]*right[t]+left[t]*right[s]);
            a[6+s]+=.5*g*(left[s]+right[s]);
            a[9+s]+=.5*h*(left[s]+right[s]);
        }
        a[12]+=g*g;
        a[13]+=.5*(left[1]*v(2,m)+right[1]*v(-2,m));
        for(int z=0;z<4;z++)a[14]+=u[z]*w[z]/16;
        a[15]+=g*v(0,m);
        a[16]+=g*v(4,m);
    }
    for(double& e:a)e/=12*V;
    return a;
}
