    // Verify every new lag in site-time coordinates, independently of the
    // observer's block indices. Positive and negative odd lags get equal weight.
    Lattice audit_box(4,12,true);
    Reader audit(4,12);
    Random audit_rng(176290);
    const Field original=audit_box.initialize(audit_rng,true);
    std::vector<Waves> plain(audit.n), smooth(audit.n);
    for (int t=0; t<audit.n; ++t) {
        double plaq=0., error=0.;
        auto pair=audit.slice(audit_box,original,t,plaq,error);
        plain[t]=pair.first;
        smooth[t]=pair.second;
    }
    for (int parity=0; parity<2; ++parity) {
        const auto actual=sample(audit,audit_box,original,parity,1,913);
        const int base=5*audit.modes+4;
        for (int lag=2; lag<=audit.n/2; ++lag) for (int m=0; m<audit.modes; ++m) {
            double target=0.;
            for (int t=0; t<audit.n; ++t) if (t%2!=parity) {
                for (int sign : {-1,1}) for (int d=0; d<3; ++d) {
                    const int tt=(t+sign*lag+audit.n)%audit.n;
                    const auto& partner=(tt%2==parity) ? plain[tt] : smooth[tt];
                    target+=std::real(std::conj(smooth[t][m][d])*partner[m][d])/(3*audit.n);
                }
            }
            if (std::abs(actual[base+(lag-2)*audit.modes+m]-target)>2.e-13)
                throw std::logic_error("signed odd lag, raw wall, or periodic wrap");
        }
    }
