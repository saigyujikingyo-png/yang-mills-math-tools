#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"

int main(int argc, char** argv) {
    using namespace prefix34;
    if (argc == 2 && std::string(argv[1]) == "--check") {
        test_geometry();
        return 0;
    }
    if (argc != 7) return 2;
    const int side = std::stoi(argv[1]), chain = std::stoi(argv[2]);
    const int frames = std::stoi(argv[3]), warm = std::stoi(argv[4]);
    const int stride = std::stoi(argv[5]);
    Random rng(std::stoull(argv[6]) + 1000000007ULL*side + 1000003ULL*chain);
    Geometry geo(side);
    Lattice box(side, nt, true);
    Field field = box.initialize(rng, chain % 2);
    for (int i = 0; i < warm; ++i) box.sweep(field, beta, rng);
    const std::array<int, 12> lags{2,3,4,5,6,7,8,9,10,11,22,23};
    for (int frame = 0; frame < frames; ++frame) {
        for (int i = 0; i < stride; ++i) box.sweep(field, beta, rng);
        LocalReads d(geo, box, field);
        std::array<double, 15> row{};
        std::array<double, nt> sum{};
        for (int t = 0; t < nt; ++t) for (int p = 0; p < geo.v; ++p) {
            int k = t*geo.v+p;
            double left = d.four[wrap(t-1, nt)*geo.v+p];
            double right = d.four[wrap(t+1, nt)*geo.v+p];
            sum[t] += d.four[k];
            row[12] += d.raw[k]*d.raw[k];
            row[13] += d.raw[k]*(left+right)/2;
            row[14] += left*right;
        }
        for (int t = 0; t < nt; ++t)
            for (size_t j = 0; j < lags.size(); ++j)
                row[j] += sum[t]*sum[wrap(t+lags[j], nt)];
        for (double& value : row) value /= nt*geo.v;
        local::emit(row);
    }
    return std::cout.good() ? 0 : 4;
}
