// Frozen opposite slices in the unchanged four-dimensional periodic Wilson code.
#define main original_wilson_program
#include "../slabs/heatbath.cpp"
#undef main

namespace {

constexpr int length = 6, period = 24, edge = 2, half_period = 12;
constexpr double coupling = 2.299188;
using TimeSeries = std::array<double, period>;

int time_index(int t) {
    return (t % period + period) % period;
}

TimeSeries square_values(const std::vector<std::array<double, 3>>& values) {
    TimeSeries result;
    for (int t = 0; t < period; ++t) result[t] = values[t][1];
    return result;
}

double difference(const TimeSeries& w, int origin, int sign, int distance) {
    return w[time_index(origin + sign * (distance + edge))]
           - w[time_index(origin + sign * distance)];
}

double paired(const TimeSeries& w, int offset, int j, int radius) {
    double total = 0;
    for (int z : {offset, offset + half_period}) {
        for (int shift = -radius; shift <= radius; ++shift) {
            total += difference(w, z, 1, j + shift) * difference(w, z, -1, j - shift);
        }
    }
    return total / (2 * (2 * radius + 1));
}

void verify() {
    Random source(145711), updates(74519);
    Slab lattice(length, period, 0, source, true, true);
    lattice.verify_local_action(source);
    const auto w = square_values(lattice.matched_slices(edge));
    for (int j = 1; j <= 4; ++j) {
        double direct = 0;
        for (int t = 0; t < period; ++t)
            direct += (w[time_index(t + edge)] - w[t]) *
                      (w[time_index(t - 2 * j - edge)] - w[time_index(t - 2 * j)]);
        direct /= period;
        const int radius = j == 1 ? 0 : (j == 4 ? 2 : 1);
        for (int r : {0, radius}) {
            double translated = 0;
            for (int o = 0; o < half_period; ++o) translated += paired(w, o, j, r);
            if (std::abs(translated / half_period - direct) > 1.e-13)
                throw std::runtime_error("Reflection translations failed");
        }
    }
    constexpr int offset = 7;
    const auto before = lattice.snapshot();
    lattice.sweep(coupling, updates, offset, half_period);
    const auto after = lattice.snapshot();
    for (std::size_t i = 0; i < before.size(); ++i) {
        const int t = i / (4 * length * length * length);
        const bool fixed = i % 4 != 0 && t % half_period == offset;
        if ((before[i] == after[i]) != fixed)
            throw std::runtime_error("Incorrect frozen or dynamic link");
    }
    std::cout << "Wilson action, all reflection offsets and every frozen link verified\n";
}

void sample(int chain, bool hot, std::uint64_t seed_outer, std::uint64_t seed_inner,
            int burn, int blocks, int outer_per_block, int inner_steps, bool all_reads) {
    if (inner_steps < 4 || inner_steps % 4 || burn < 0 || blocks < 1 || outer_per_block < 1)
        throw std::invalid_argument("Invalid run lengths");
    Random outer(seed_outer), inner(seed_inner);
    Slab lattice(length, period, 0, outer, hot, true);
    for (int step = 0; step < burn; ++step) lattice.sweep(coupling, outer);
    std::cout << std::setprecision(15)
              << "chain,start,seed_outer,seed_inner,block,draw,offset,p,z";
    for (std::string name : {"w", "first", "last"})
        for (int t = 0; t < period; ++t) std::cout << ',' << name << t;
    if (all_reads) {
        for (int lag = 0; lag <= half_period; lag += edge) std::cout << ",c" << lag;
        for (int j = 1; j <= 4; ++j) std::cout << ",all_b" << j;
    }
    std::cout << '\n';
    for (int k = 0; k < blocks * outer_per_block; ++k) {
        for (int i = 0; i < 6; ++i) lattice.sweep(coupling, outer);
        const int offset = (5 * k + chain) % half_period;
        const auto observed = lattice.matched_slices(edge);
        const TimeSeries w = square_values(observed);
        double plaquette = 0, winding_pair = 0;
        for (const auto& s : observed) {
            plaquette += s[0] / period;
            winding_pair += s[2] / period;
        }
        std::array<TimeSeries, 2> mean{};
        std::array<double, 7> correlations{};
        std::array<double, 4> all_direct{};
        for (int step = 1; step <= inner_steps; ++step) {
            lattice.sweep(coupling, inner, offset, half_period);
            if (step % 2 == 0) {
                const auto sample_w = square_values(lattice.matched_slices(edge));
                auto& part = mean[step > inner_steps / 2];
                for (int t = 0; t < period; ++t) part[t] += sample_w[t] / (inner_steps / 4);
                if (all_reads) {
                    const double normalizer = 2. / (period * inner_steps);
                    for (int t = 0; t < period; ++t) {
                        for (int lag = 0; lag <= half_period; lag += edge)
                            correlations[lag/edge] += normalizer * (sample_w[t] - .44)
                                * (sample_w[time_index(t+lag)] - .44);
                        for (int j = 1; j <= 4; ++j)
                            all_direct[j-1] += normalizer * difference(sample_w, t, 1, 0)
                                * difference(sample_w, t-2*j, -1, 0);
                    }
                }
            }
        }
        std::cout << chain << ',' << (hot ? "hot" : "cold") << ',' << seed_outer << ','
                  << seed_inner << ',' << k / outer_per_block << ',' << k % outer_per_block
                  << ',' << offset << ',' << plaquette << ',' << winding_pair;
        for (const auto& series : {w, mean[0], mean[1]})
            for (double x : series) std::cout << ',' << x;
        if (all_reads) {
            for (double x : correlations) std::cout << ',' << x;
            for (double x : all_direct) std::cout << ',' << x;
        }
        std::cout << '\n';
        if ((k + 1) % outer_per_block == 0) std::cout << std::flush;
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string(argv[1]) == "--self-test") {
            verify();
        } else if (argc == 9 || (argc == 10 && std::string(argv[9]) == "--all-reads")) {
            const std::string start = argv[2];
            if (start != "hot" && start != "cold") throw std::invalid_argument("Invalid start");
            sample(std::stoi(argv[1]), start == "hot", std::stoull(argv[3]), std::stoull(argv[4]),
                   std::stoi(argv[5]), std::stoi(argv[6]), std::stoi(argv[7]), std::stoi(argv[8]),
                   argc == 10);
        } else {
            throw std::invalid_argument("Use --self-test or chain start seed_outer seed_inner burn blocks draws inner_steps");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
