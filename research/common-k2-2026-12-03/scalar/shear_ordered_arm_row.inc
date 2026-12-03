// Inserted as the products member of the byte-identified, archived sampler.
// Only this contraction of the original field observables changes with order.
Row products(const Series& means,int offset) const {
    constexpr int order=YM_PROPAGATION_ORDER;
    static_assert(order>=0 && (order+3)/2+2<=width,"reflected source leaves its slab");
    Row row{};
    for(int c=offset;c<period;c+=width) for(int a=0;a<3;++a) {
        auto pair=[&](int lag,int left,int right) {
            const int i=lag/2,j=lag-i;
            auto split=[&](int u,int v) {
                const double l=left==2 ? -means[wrap(c-u-2)][a][2] : means[wrap(c-u)][a][left];
                return l*means[wrap(c+v)][a][right];
            };
            return (split(i,j)+split(j,i))/2;
        };
        for(int j=0;j<2;++j) {
            const int lag=order+j;
            for(int i=0;i<2;++i)
                row[2*j+i]+=(pair(lag+1,i,2)+pair(lag+1,2,i))/2;
            row[4+3*j]+=pair(lag,0,0);
            row[5+3*j]+=(pair(lag,0,1)+pair(lag,1,0))/2;
            row[6+3*j]+=pair(lag,1,1);
            row[10+j]+=pair(lag+1,2,2);
        }
    }
    for(double& entry:row) entry*=double(volume*width)/(3*period);
    return row;
}
