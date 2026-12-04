    // Alternate spatial slices are held fixed in all conditional paths.
    // Their bare loop is measurable without using a fluctuating neighbour.
    std::vector<Waves> fixed(blocks);
    for (int b=0; b<blocks; ++b) {
        const int t=(2*b+parity)%g.n;
        Planes plane(g.l);
        for (int x=0; x<g.v; ++x) {
            Three trace;
            for (int a=0; a<3; ++a) {
                auto e=g.edges(t,x,a);
                trace[a]=dot(mul(parent[e[0]],parent[e[1]]),mul(parent[e[2]],parent[e[3]]));
            }
            for (int d=0; d<3; ++d) {
                const int z=g.coordinate[x][d];
                plane[z][d]+=trace[(d+2)%3]-trace[(d+1)%3];
            }
        }
        fixed[b]=g.transform(plane);
    }
    for (int lag=2; lag<=blocks; ++lag) {
        const auto base=rows.size();
        rows.resize(base+modes,0.);
        for (int b=0; b<blocks; ++b) {
            const int plus=(b+(lag+1)/2)%blocks;
            const int minus=(b-lag/2+blocks)%blocks;
            for (int m=0; m<modes; ++m) for (int d=0; d<3; ++d) {
                const Complex partner=(lag%2==0) ? average[plus][m][d] :
                    (fixed[plus][m][d]+fixed[minus][m][d])/2.;
                rows[base+m]+=norm*(std::conj(average[b][m][d])*partner).real();
            }
        }
    }
