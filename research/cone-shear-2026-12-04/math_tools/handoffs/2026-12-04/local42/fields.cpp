#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const int chain = std::stoi(argv[1]);
    const int frames = std::stoi(argv[2]);
    const auto seed = std::stoull(argv[3]);
    if (chain < 0 || chain >= 32 || frames < 1 || frames > 32) return 2;
    constexpr int side = 6, nt = 288;
    constexpr double beta = 2.299188;
    boundary::Lattice box(side, nt, true);
    Random rng(seed + paired::stream_offset(side, chain));
    auto field = box.initialize(rng, chain % 2);
    for (int k = 0; k < 320; ++k) box.sweep(field, beta, rng);
    for (int f = 0; f < frames; ++f) {
        for (int k = 0; k < 5; ++k) box.sweep(field, beta, rng);
        std::cout.write(reinterpret_cast<const char*>(field.data()), field.size() * sizeof(Q));
    }
    return std::cout.good() ? 0 : 3;
}
