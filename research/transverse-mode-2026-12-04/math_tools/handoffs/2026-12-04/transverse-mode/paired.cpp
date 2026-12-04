#define PREFIX34_LIBRARY
#include "../prefix34-measure/observe.cpp"
#include <complex>

int main(int argc, char** argv) {
    using namespace prefix34;
    if (argc == 2 && std::string(argv[1]) == "--check") { test_geometry(); return 0; }
    if (argc != 7) return 2;
    const int l = std::stoi(argv[1]), chain = std::stoi(argv[2]), frames = std::stoi(argv[3]);
    const int warm = std::stoi(argv[4]), stride = std::stoi(argv[5]);
    Random rng(std::stoull(argv[6]) + 1000000007ULL*l + 1000003ULL*chain);
    Geometry geo(l);
    Lattice box(l, nt, true);
    Field field = box.initialize(rng, chain % 2);
    for (int i = 0; i < warm; ++i) box.sweep(field, beta, rng);
    using Amp = std::complex<double>;
    const std::array<int, 9> lags{1, 2, 3, 2, 3, 4, l*l/4, l*l/4+1, l*l/4+2};
    std::vector<Amp> phase(l);
    for (int z = 0; z < l; ++z) phase[z] = std::polar(1.0, 2*std::acos(-1.0)*z/l);
    for (int frame = 0; frame < frames; ++frame) {
        for (int i = 0; i < stride; ++i) box.sweep(field, beta, rng);
        LocalReads data(geo, box, field);
        std::vector<std::array<Amp, 2>> bare(nt), four(nt);
        std::array<double, 21> row{};
        const double norm = nt * geo.v;
        for (int t = 0; t < nt; ++t) for (int p = 0; p < geo.v; ++p) {
            const int at = t*geo.v+p, z = p/(l*l);
            const double g = data.raw[at], f = data.four[at];
            bare[t][0] += phase[z]*g; bare[t][1] += phase[z]*phase[z]*g;
            four[t][0] += phase[z]*f; four[t][1] += phase[z]*phase[z]*f;
            const double left = data.four[wrap(t-1,nt)*geo.v+p];
            const double right = data.four[wrap(t+1,nt)*geo.v+p];
            row[18] += g*g/norm;
            row[19] += g*(left+right)/(2*norm);
            row[20] += left*right/norm;
        }
        for (int j = 0; j < 9; ++j) for (int t = 0; t < nt; ++t) for (int k = 0; k < 2; ++k) {
            const int u = wrap(t+lags[j],nt);
            double value;
            if (lags[j] == 1)
                value = std::real(std::conj(bare[t][k])*four[u][k]+std::conj(four[t][k])*bare[u][k])/2;
            else
                value = std::real(std::conj(four[t][k])*four[u][k]);
            row[2*j+k] += value/norm;
        }
        local::emit(row);
    }
    return std::cout.good() ? 0 : 4;
}
