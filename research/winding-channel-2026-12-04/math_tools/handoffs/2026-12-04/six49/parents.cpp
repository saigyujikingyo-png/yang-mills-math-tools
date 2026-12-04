#define YM_FREE_ARC_BOUNDARY_NO_MAIN
#include "scalar/mixed_paired_free_arc_boundary.cpp"
#include "field.hpp"
#include <fstream>

int main(int argc, char** argv) {
    if (argc != 7) return 2;
    const int chain = std::stoi(argv[1]), frames = std::stoi(argv[2]);
    const int warm = std::stoi(argv[3]), stride = std::stoi(argv[4]);
    Random rng(std::stoull(argv[5]) + paired::stream_offset(6, chain));
    boundary::Lattice box(6, 288, true);
    auto field = box.initialize(rng, chain % 2);
    for (int i = 0; i < warm; ++i) box.sweep(field, 2.299188, rng);
    std::ofstream out(argv[6], std::ios::binary);
    for (int i = 0; i < frames; ++i) {
        for (int j = 0; j < stride; ++j) box.sweep(field, 2.299188, rng);
        out.write(reinterpret_cast<const char*>(field.data()), field.size()*sizeof(Q));
    }
    return out ? 0 : 3;
}
