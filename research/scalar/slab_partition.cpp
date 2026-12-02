// Independently started, fixed-coupling histories of the unnormalized Wilson action.
#define main original_heatbath_main
#include "../slabs/heatbath.cpp"
#undef main

int main(int argc, char** argv) {
    if (argc != 8) {
        std::cerr << "Usage: slab_partition L s beta hot seed warmup samples\n";
        return 2;
    }
    try {
        const int size = std::stoi(argv[1]);
        const int steps = std::stoi(argv[2]);
        const double beta = std::stod(argv[3]);
        const bool hot = std::stoi(argv[4]) != 0;
        Random random(std::stoull(argv[5]));
        const int warmup = std::stoi(argv[6]);
        const int samples = std::stoi(argv[7]);
        if (size < 3 || steps < 2 || beta < 0 || warmup < 0 || samples < 1)
            throw std::invalid_argument("Invalid Wilson slab parameters");
        Slab slab(size, steps, 0., random, hot);
        if (!hot && slab.action() != 0.)
            throw std::runtime_error("A cold unit-endface configuration must have zero deficit");
        for (int j = 0; j < warmup; ++j) slab.sweep(beta, random);
        for (int j = 0; j < samples; ++j) {
            slab.sweep(beta, random);
            const double value = slab.action();
            std::cout.write(reinterpret_cast<const char*>(&value), sizeof(value));
        }
    } catch (const std::exception& err) {
        std::cerr << err.what() << '\n';
        return 1;
    }
    return 0;
}
