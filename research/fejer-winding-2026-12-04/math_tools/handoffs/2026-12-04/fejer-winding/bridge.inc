// Freeze the two complete spatial faces at t-1 and t+1.
// Leave both neighboring temporal link layers and the central spatial links mobile.
void near_sweep(const Lattice& box, Field& field, int t, Random& random) {
    for (int x = 0; x < V; ++x)
        box.update_edge(field, 4 * (wrap(t - 1) * V + x), beta, random);
    for (int x = 0; x < V; ++x)
        for (int d = 0; d < 4; ++d)
            box.update_edge(field, 4 * (t * V + x) + d, beta, random);
}

// Origins twelve steps apart have disjoint mobile links and do not share a face.
void endpoint_rows(const Lattice& box, const Field& parent, int offset,
                   U64 seed, const Series& avg, Row& row) {
    for (int i = 0; i < blocks; ++i) {
        const int wall = offset + width * i;
        for (int normal = 0; normal < 3; ++normal) {
            for (int j = 1; j <= 13; ++j) {
                const int l = j <= 8 ? place[j - 1][0] : j / 2;
                const int r = j - l;
                const auto& a = avg[wrap(wall - l)][normal];
                const auto& b = avg[wrap(wall + r)][normal];
                const auto& c = avg[wrap(wall - r)][normal];
                const auto& d = avg[wrap(wall + l)][normal];
                const double fact = 1. / (12 * blocks);
                row[99 + j] += fact * (a[magnetic] * b[winding] + a[winding] * b[magnetic]
                                    + c[magnetic] * d[winding] + c[winding] * d[magnetic]);
                if (j % 2 == 0 && j <= 10)
                    row[112 + j / 2] += 2 * fact * (a[winding] * b[winding] + c[winding] * d[winding]);
            }
        }
    }
    Field left = parent, right = parent;
    for (int center = offset; center < N; center += 12) {
        Random first(mix(seed ^ (0x87aab409e7b6932bULL + center)));
        Random second(mix(seed ^ (0xf184425ed06e821fULL + center)));
        std::array<double,3> l{}, r{};
        for (int j = 1; j <= 12; ++j) {
            near_sweep(box, left, center, first);
            near_sweep(box, right, center, second);
            if (j % 4 != 0) continue;
            const auto a = slice(box, left, center, true).smooth;
            const auto b = slice(box, right, center, true).smooth;
            for (int normal = 0; normal < 3; ++normal) {
                l[normal] += a[normal][winding] / 3;
                r[normal] += b[normal][winding] / 3;
            }
        }
        for (int normal = 0; normal < 3; ++normal)
            row[118] += l[normal] * r[normal] / (3 * (N / 12));
    }
}
